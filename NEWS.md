# blockqr (development version)

* Euclidean `bdist()` on fewer than 10 columns now uses the direct kernel
  on one thread too (the BLAS path started at 2 columns). It is as fast or
  faster there and gives `dist()`'s exact bits, so checks such as
  `identical(pam(x, 2), pam(dist(x), 2))` hold for narrow data. Option
  `blockqr.dist_gram_min` still sets the cutoff.

* `blockqr_enable()` switches base R's `lm()`, `glm.fit()`, `qr()`,
  `cor()`, `cov()`, `var()`, `dist()`, `scale()`, `acf()` and `filter()`
  to `blockqr`'s versions for the session, so installed packages use them
  without being edited. `blockqr_disable()` switches back.

# blockqr 0.1.0

First release. Faster drop-ins for base R numerical routines that return
the same results, with the same arguments, `NA` handling, attributes,
errors and warnings. Small problems are handed to base R (`path = "auto"`).

## QR decomposition and model fits

* `bqr()`: blocked Householder QR with `dqrdc2` limited-pivoting
  semantics, for `qr()`. Rank and pivot are identical to
  `qr(LAPACK = FALSE)` and the result works with `qr.coef()`, `qr.qty()`
  and the other `qr.*()` functions. `LAPACK = TRUE` and complex input go to
  `base::qr()`. Long factorizations can be interrupted with Ctrl-C.
* `bqr_qty()`, `bqr_qy()`, `bqr_coef()`: blocked application of Q and
  Q^T, and least-squares coefficients, for many right-hand sides.
* `bqr_lm_fit()`, `bqr_lm.fit()`, `bqr_lm.wfit()`: equivalents of
  `.lm.fit()`, `lm.fit()` and `lm.wfit()`. With several responses each is
  fitted exactly as if alone, as in base R; with `tol <= 0` and an exact
  zero on the diagonal of R the back-solve stops at the zero, as `dqrsl`
  does.
* `blm()`: `lm()` equivalent returning a genuine `"lm"` object.
* `bqr_glm.fit()`: fitting method for
  `glm(method = "bqr_glm.fit")`.
* `bqr_lm.wfit()` and `bqr_glm.fit()` (and so `blm(weights = )`) take the
  `tol` and `wtol` arguments that R-devel adds to `lm.wfit()` and
  `glm.fit()`, with the same results on every R version; on R-devel,
  `bqr_glm.fit()` also leaves cases with zero prior weight out of the AIC,
  as `glm.fit()` there does.
* `path = "auto"` uses the blocked code only where it was faster in the
  package benchmarks (`bqr_use_blocked()`):
  - `p >= 64` and `n * p^2 >= 2e8`, so break-even cases such as
    n = 1e5, p = 50 stay with base R.
  - On Linux with a multithreaded BLAS, also `p >= 300` or `n / p <= 300`
    (arguments `tall_max` and `tall_p_min`). On 16-core Linux servers
    with OpenBLAS, threads speed up base R on very tall matrices and the
    blocked code was up to 1.7x slower there (least squares at
    100,000 x 200: 0.90x on x86, 1.00x with the rule). The BLAS thread
    count is read at each call (OpenBLAS, FlexiBLAS, MKL, BLIS); with one
    BLAS thread, an unknown count, or on Windows the condition does not
    apply.
  - On macOS, also `p >= 300` or `n / p <= 10,000`. On an M1 Pro with
    OpenBLAS a logistic fit was 0.8x blocked at 2,000,000 x 100 and
    0.4-0.5x at 3,000,000 x 64, against 1.2-1.3x at 1,000,000 x 100.
  - Never with R's reference BLAS (`Rblas`, the default on Windows and in
    CRAN's macOS build, or a netlib `libblas`; argument `fast_blas`,
    option `blockqr.fast_blas`). Its level-3 routines are plain loops, and
    there the blocked QR was 0.6-0.9x the speed of base R and least
    squares 0.4-0.8x, at every size measured (with OpenBLAS on the same
    machine: 0.9-3.9x and 0.8-3.7x, the low ends at 64 columns, where
    `path = "auto"` uses base R anyway on most shapes). On Windows the
    BLAS cannot be identified, so set `options(blockqr.fast_blas = TRUE)`
    if you replaced `Rblas.dll` with an optimized build. The other
    functions are unaffected and stay fast with the reference BLAS
    (`bcor()` 38-47x, `bdist()` 3-19x).
* Arguments are validated: `nb` must be a whole number in 1..4096 and
  `tol` a single finite number; `bqr_qty()`, `bqr_qy()` and `bqr_coef()`
  check that the `qr` object's `rank` and `qraux` are consistent, and
  `bqr_qty()` and `bqr_qy()` reject `NA`, `NaN` and `Inf` in `y`, as
  `qr.qty()` and `qr.qy()` do.

## Correlation and covariance

* `bcor()`, `bcov()`, `bvar()`: drop-ins for `cor()`, `cov()`, `var()`.
  Same results (to rounding), `NA` handling, dimnames, errors and warnings
  for every `use =` option and method, including the exact pattern of
  base R's "the standard deviation is zero" warning.
  - Pearson: all cross products from one level-3 BLAS call; 2-19x faster
    single-threaded and up to 34x with a multithreaded BLAS for p >= 25.
  - `use = "pairwise.complete.obs"`: masked matrix products, with
    ill-conditioned pairs recomputed exactly; 5-14x faster.
  - Kendall: Knight's O(n log n) algorithm instead of base R's O(n^2) one,
    with identical results; 30x at n = 1,000, 180x at n = 10,000.
  - Spearman: column ranking in C (identical ranks, threaded); with
    `use = "pairwise.complete.obs"`, one sort per column instead of base
    R's re-ranking of every pair (7-13x on one thread).
  - Kendall and Spearman kernels run on `threads` threads (argument of
    `bcor()` and `bcov()`, option `blockqr.threads`) in OpenMP builds;
    results do not depend on the number of threads.
  - Means and sums of squares use compensated summation instead of long
    double, which is a slow software type on Linux/ARM64.

## Distances

* `bdist()`: drop-in for `dist()` (all six methods, same `NA`/`Inf`
  handling and attributes).
  - Euclidean: tiled BLAS products of the centered data, with near pairs
    recomputed directly; 2-25x on one thread. With missing values the same
    products also run on the missingness pattern (3-7x on one thread).
    When running multithreaded under OpenMP, this path is used only from
    1,000 columns (300 on Linux/ARM64; option `blockqr.dist_gram_min`): on
    16-core Linux servers the threaded direct kernel was faster below that
    (checked at 5,000-20,000 rows by 4-500 columns).
  - Euclidean and Manhattan distances outside that path give base R's
    exact bits, so ties, ranks and `hclust()` merges are unchanged
    (whether this R fuses `dist += dev * dev` into one fma is probed once
    per session).
  - Other methods: a cache-tiled kernel, multithreaded with OpenMP where
    the compiler supports it (`threads`, option `blockqr.threads`); 6-43x
    on 8 threads, 1-7x single-threaded.
  - `method = "binary"`: bit-packed rows and popcounts; identical results,
    40-330x faster on one thread (up to 960x on 8).

## Scaling and time series

* `bscale()`: drop-in for `scale()`, bit-for-bit identical (attributes of
  the input included), 6-8x faster.
* `bacf()`: drop-in for `acf()` using zero-padded FFTs (missing values via
  FFTs of the missingness pattern); 2x at lag 128, 29x at lag 1000, 110x at
  lag 5000. `path = "auto"` uses the FFT from lag 128. `type = "partial"`
  goes to `pacf()`. Series with `Inf` or values whose squares
  overflow go to `acf()`, since an FFT would spread them over every lag.
* `bfilter()`: drop-in for `filter(method = "convolution")` with a
  vectorized, optionally multithreaded direct kernel (no FFT, so no
  accuracy loss next to large values): 3-10x on one thread, up to 21x on 8,
  and 14-41x on series of 10-100 million values on Linux servers.
* With `path = "auto"`, `bacf()` and `bfilter()` decide before copying the
  input, so small problems run at base R's speed.

## Options and errors

* `path` argument and option `blockqr.path` (`"auto"`, `"blocked"`,
  `"base"`) choose the code; invalid values give a clear error.
  `blm()` and the fitter functions follow the option.
* Option `blockqr.verbose`: with `TRUE`, calls with `path = "auto"`
  report the route they took with `message()`, e.g.
  `bdist: blocked kernel (Gram path)` or `blm: base R (.lm.fit)`.
* Option `blockqr.nb`: block size of every QR function.
* `threads` (a whole number) and the numeric cutoff options are
  validated, `threads` before any hand-off to base R.
* Errors and warnings name the user's call, as base R's do, never an
  internal one.

## Validation

* Checked against base R beyond the test suite (see the Compatibility
  article): random differential tests, R's own regression tests and help
  examples, other packages' test suites, a 256-bit reference for accuracy,
  sanitizers, valgrind, rchk and three BLAS libraries.
