# Changelog

## blockqr 0.1.0

- [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
  [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
  [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md):
  drop-ins for [`cor()`](https://rdrr.io/r/stats/cor.html),
  [`cov()`](https://rdrr.io/r/stats/cor.html),
  [`var()`](https://rdrr.io/r/stats/cor.html). Same results (to
  rounding), `NA` handling, dimnames, errors and warnings for every
  `use =` option and method.
  - Pearson: all cross products from one level-3 BLAS call; 4-22x faster
    single-threaded and up to 34x with a multithreaded BLAS for p \>=
    25.
  - `use = "pairwise.complete.obs"`: masked matrix products, with
    ill-conditioned pairs recomputed exactly; 5-14x faster.
  - Kendall: Knight’s O(n log n) algorithm instead of base R’s O(n^2)
    one, with identical results; 6x at n = 1,000, 180x at n = 10,000.
  - Spearman: column ranking in C (identical ranks, threaded); with
    `use = "pairwise.complete.obs"`, one sort per column instead of base
    R’s re-ranking of every pair (7-13x on one thread).
  - Means and sums of squares use compensated summation instead of long
    double, which is a slow software type on Linux/ARM64.
- [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md):
  drop-in for [`dist()`](https://rdrr.io/r/stats/dist.html) (all six
  methods, same `NA`/`Inf` handling and attributes).
  - Euclidean: tiled BLAS products of the centred data, with near pairs
    recomputed directly; 2-25x on one thread. With missing values the
    same products also run on the missingness pattern (3-7x on one
    thread). When running multithreaded under OpenMP, this path is used
    only from 1,000 columns (300 on Linux/ARM64; option
    `blockqr.dist_gram_min`): on 16-core Linux servers the threaded
    direct kernel was faster below that (checked at 5,000-20,000 rows by
    4-500 columns).
  - Other methods: a cache-tiled kernel, multithreaded with OpenMP where
    the compiler supports it (`threads`, option `blockqr.threads`);
    6-43x on 8 threads, 1-7x single-threaded.
  - `method = "binary"`: bit-packed rows and popcounts; identical
    results, 40-330x faster on one thread (up to 960x on 8).
- [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md):
  drop-in for [`scale()`](https://rdrr.io/r/base/scale.html),
  bit-for-bit identical, 6-8x faster.
- [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md):
  drop-in for [`acf()`](https://rdrr.io/r/stats/acf.html) using
  zero-padded FFTs (missing values via FFTs of the missingness pattern);
  2x at lag 128, 29x at lag 1000, 110x at lag 5000. `path = "auto"` uses
  the FFT from lag 128. `type = "partial"` goes to
  [`pacf()`](https://rdrr.io/r/stats/acf.html).
- [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md):
  drop-in for `filter(method = "convolution")` with a vectorized,
  optionally multithreaded direct kernel (no FFT, so no accuracy loss
  next to large values): 3-10x on one thread, up to 21x on 8, and 14-41x
  on series of 10-100 million values on Linux servers.
- First version prepared for CRAN.
- Validated against base R beyond the test suite (see the Validation
  article): random differential tests, R’s own regression tests and help
  examples, other packages’ test suites, a 256-bit reference for
  accuracy, sanitizers, valgrind, rchk and three BLAS libraries. Fixed
  what that found:
  - [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md)’s
    warning “the standard deviation is zero” now follows base R’s pair
    loop exactly (base R skips a constant column with no column before
    it and only columns with `NA` after it, but not one with a column of
    `NA` before it).
  - Euclidean and Manhattan
    [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
    on data without missing values now give base R’s exact bits when the
    Gram shortcut is not used (before, sums were reordered for speed,
    which turned some exact ties into near-ties and could change ranks
    and [`hclust()`](https://rdrr.io/r/stats/hclust.html) merges).
    Whether this R fuses `dist += dev * dev` into one fma is probed once
    per session.
  - Kendall correlations with one complete row lost base R’s quirk of
    dropping the dimnames (`Rank()` turns a one-row matrix into
    `row(x)`).
  - Errors and warnings from
    [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
    [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
    [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
    and
    [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
    could name an internal call instead of the user’s.
  - [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md)’s
    Kendall and Spearman kernels ignored the `blockqr.threads` option.
  - [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
    and
    [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
    with `path = "auto"` copied the input before handing small problems
    to [`acf()`](https://rdrr.io/r/stats/acf.html) /
    [`filter()`](https://rdrr.io/r/stats/filter.html), which made the
    hand-off up to 50% slower than calling base R directly. The decision
    now comes first.
  - [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) and
    [`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md)
    with several responses gave last-bit differences from fitting each
    response alone (base R gives identical results, and forecast’s tests
    rely on it); each response is now processed on its own.
  - [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
    dropped attributes of the input other than `dim` and `dimnames`
    (base R keeps them; vegan relies on it).
- Arguments are validated: `nb` must be a whole number in 1..4096 and
  `tol` a single finite number (previously bad values were silently
  coerced, and a huge `nb` overflowed in the C code and returned wrong
  results).
- [`bqr_qty()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md),
  [`bqr_qy()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
  and
  [`bqr_coef()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
  check that the `qr` object’s `rank` and `qraux` are consistent before
  calling C.
- With `tol <= 0` and an exact zero on the diagonal of R,
  [`bqr_lm_fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm_fit.md)
  now back-solves like `dqrsl` (stopping at the zero), matching
  [`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html).
- Complex input to
  [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md)
  always goes to [`base::qr()`](https://rdrr.io/r/base/qr.html).
- `path = "auto"` for
  [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md),
  [`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md),
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) and
  [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md):
  on Linux with a multithreaded BLAS, very tall matrices with fewer than
  300 columns and more than 300 rows per column now go to base R
  ([`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)
  gains `tall_max` and `tall_p_min`, options `blockqr.tall_max` and
  `blockqr.tall_p_min`). On 16-core Linux servers with OpenBLAS, threads
  speed up base R there and the blocked code was up to 1.7x slower
  (least squares at 100,000 x 200: 0.90x on x86, now 1.00x). The BLAS
  thread count is read at each call (OpenBLAS, FlexiBLAS, MKL, BLIS);
  with one BLAS thread, an unknown count, or on macOS and Windows the
  rule is unchanged.
- Long factorizations can be interrupted with Ctrl-C (checked between
  panels).
- The automatic cutoff now requires `p >= 64` (was 32), so break-even
  cases such as n = 1e5, p = 50 stay with base R.
- [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md):
  blocked Householder QR with `dqrdc2` limited-pivoting semantics (rank
  and pivot identical to `qr(LAPACK = FALSE)`), automatic fallback to
  [`base::qr()`](https://rdrr.io/r/base/qr.html) for small problems
  (`path`,
  [`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)).
- [`bqr_qty()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md),
  [`bqr_qy()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md),
  [`bqr_coef()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md):
  blocked application of Q, Q^T.
- [`bqr_lm_fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm_fit.md),
  [`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md),
  [`bqr_lm.wfit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md):
  [`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html),
  [`lm.fit()`](https://rdrr.io/r/stats/lmfit.html),
  [`lm.wfit()`](https://rdrr.io/r/stats/lmfit.html) equivalents.
- [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md):
  [`lm()`](https://rdrr.io/r/stats/lm.html) equivalent returning a
  genuine `"lm"` object.
- [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md):
  fitting method for `glm(method = bqr_glm.fit)`.
