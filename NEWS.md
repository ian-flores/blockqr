# blockqr 0.1.0

* `bcor()`, `bcov()`, `bvar()`: drop-ins for `cor()`, `cov()`, `var()`.
  Same results (to rounding), `NA` handling, dimnames, errors and warnings
  for every `use =` option and method.
  - Pearson: all cross products from one level-3 BLAS call; 4-22x faster
    single-threaded and up to 34x with a multithreaded BLAS for p >= 25.
  - `use = "pairwise.complete.obs"`: masked matrix products, with
    ill-conditioned pairs recomputed exactly; 5-14x faster.
  - Kendall: Knight's O(n log n) algorithm instead of base R's O(n^2) one,
    with identical results; 6x at n = 1,000, 180x at n = 10,000.
  - Spearman: column ranking in C (identical ranks, threaded); with
    `use = "pairwise.complete.obs"`, one sort per column instead of base
    R's re-ranking of every pair (7-13x on one thread).
  - Means and sums of squares use compensated summation instead of long
    double, which is a slow software type on Linux/ARM64.
* `bdist()`: drop-in for `dist()` (all six methods, same `NA`/`Inf`
  handling and attributes).
  - Euclidean: tiled BLAS products of the centred data, with near pairs
    recomputed directly; 2-25x on one thread. With missing values the same
    products also run on the missingness pattern (3-7x on one thread).
    When running multithreaded under OpenMP, this path is used only from
    1,000 columns (300 on Linux/ARM64; option `blockqr.dist_gram_min`): on
    16-core Linux servers the threaded direct kernel was faster below that
    (checked at 5,000-20,000 rows by 4-500 columns).
  - Other methods: a cache-tiled kernel, multithreaded with OpenMP where
    the compiler supports it (`threads`, option `blockqr.threads`); 6-43x
    on 8 threads, 1-7x single-threaded.
  - `method = "binary"`: bit-packed rows and popcounts; identical results,
    40-330x faster on one thread (up to 960x on 8).
* `bscale()`: drop-in for `scale()`, bit-for-bit identical, 6-8x faster.
* `bacf()`: drop-in for `acf()` using zero-padded FFTs (missing values via
  FFTs of the missingness pattern); 2x at lag 128, 29x at lag 1000, 110x at
  lag 5000. `path = "auto"` uses the FFT from lag 128. `type = "partial"`
  goes to `pacf()`.
* `bfilter()`: drop-in for `filter(method = "convolution")` with a
  vectorized, optionally multithreaded direct kernel (no FFT, so no
  accuracy loss next to large values): 3-10x on one thread, up to 21x on 8,
  and 14-41x on series of 10-100 million values on Linux servers.
* First version prepared for CRAN.
* Validated against base R beyond the test suite (see the Validation
  article): random differential tests, R's own regression tests and help
  examples, other packages' test suites, a 256-bit reference for accuracy,
  sanitizers, valgrind, rchk and three BLAS libraries. Fixed what that
  found:
  - `bcor()`'s warning "the standard deviation is zero" now follows base
    R's pair loop exactly (base R skips a constant column with no column
    before it and only columns with `NA` after it, but not one with a
    column of `NA` before it).
  - Euclidean and Manhattan `bdist()` on data without missing values now
    give base R's exact bits when the Gram shortcut is not used (before,
    sums were reordered for speed, which turned some exact ties into
    near-ties and could change ranks and `hclust()` merges). Whether
    this R fuses `dist += dev * dev` into one fma is probed once per
    session.
  - Kendall correlations with one complete row lost base R's quirk of
    dropping the dimnames (`Rank()` turns a one-row matrix into `row(x)`).
  - Errors and warnings from `bcor()`, `bcov()`, `bdist()` and
    `bfilter()` could name an internal call instead of the user's.
  - `bcor()`'s Kendall and Spearman kernels ignored the
    `blockqr.threads` option.
  - `bacf()` and `bfilter()` with `path = "auto"` copied the input before
    handing small problems to `acf()` / `filter()`, which made the hand-off
    up to 50% slower than calling base R directly. The decision now comes
    first.
  - `blm()` and `bqr_lm.fit()` with several responses gave last-bit
    differences from fitting each response alone (base R gives identical
    results, and forecast's tests rely on it); each response is now
    processed on its own.
  - `bscale()` dropped attributes of the input other than `dim` and
    `dimnames` (base R keeps them; vegan relies on it).
* Arguments are validated: `nb` must be a whole number in 1..4096 and `tol`
  a single finite number (previously bad values were silently coerced, and
  a huge `nb` overflowed in the C code and returned wrong results).
* `bqr_qty()`, `bqr_qy()` and `bqr_coef()` check that the `qr` object's
  `rank` and `qraux` are consistent before calling C.
* With `tol <= 0` and an exact zero on the diagonal of R, `bqr_lm_fit()`
  now back-solves like `dqrsl` (stopping at the zero), matching `.lm.fit()`.
* Complex input to `bqr()` always goes to `base::qr()`.
* `path = "auto"` for `bqr()`, `bqr_lm.fit()`, `blm()` and `bqr_glm.fit()`:
  on Linux with a multithreaded BLAS, very tall matrices with fewer than
  300 columns and more than 300 rows per column now go to base R
  (`bqr_use_blocked()` gains `tall_max` and `tall_p_min`, options
  `blockqr.tall_max` and `blockqr.tall_p_min`). On 16-core Linux servers
  with OpenBLAS, threads speed up base R there and the blocked code was
  up to 1.7x slower (least squares at 100,000 x 200: 0.90x on x86, now
  1.00x). The BLAS thread count is read at each call (OpenBLAS,
  FlexiBLAS, MKL, BLIS); with one BLAS thread, an unknown count, or on
  macOS and Windows the rule is unchanged.
* `path = "auto"` for `bqr()`, `bqr_lm.fit()`, `blm()` and `bqr_glm.fit()`
  leaves every fit to base R when the BLAS is R's reference BLAS (`Rblas`,
  the default on Windows and in CRAN's macOS build, or a netlib
  `libblas`). Its level-3 routines are plain loops, and there the blocked
  QR was 0.6-0.9x the speed of base R and least squares 0.45-0.8x, at
  every size measured (with OpenBLAS on the same machine: 1.3-3.9x). New
  argument `fast_blas` of `bqr_use_blocked()`, option `blockqr.fast_blas`;
  on Windows the BLAS cannot be identified, so set it to `TRUE` if you
  replaced `Rblas.dll` with an optimized build. The other functions are
  unaffected and stay fast with the reference BLAS (`bcor()` 38-47x,
  `bdist()` 3-19x).
* Long factorizations can be interrupted with Ctrl-C (checked between
  panels).
* The automatic cutoff now requires `p >= 64` (was 32), so break-even cases
  such as n = 1e5, p = 50 stay with base R.
* `bqr()`: blocked Householder QR with `dqrdc2` limited-pivoting semantics
  (rank and pivot identical to `qr(LAPACK = FALSE)`), automatic fallback
  to `base::qr()` for small problems (`path`, `bqr_use_blocked()`).
* `bqr_qty()`, `bqr_qy()`, `bqr_coef()`: blocked application of Q, Q^T.
* `bqr_lm_fit()`, `bqr_lm.fit()`, `bqr_lm.wfit()`: `.lm.fit()`,
  `lm.fit()`, `lm.wfit()` equivalents.
* `blm()`: `lm()` equivalent returning a genuine `"lm"` object.
* `bqr_glm.fit()`: fitting method for `glm(method = bqr_glm.fit)`.
