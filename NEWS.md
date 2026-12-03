# blockqr 0.1.0

* `bcor()`, `bcov()`, `bvar()`: drop-ins for `cor()`, `cov()`, `var()` that
  form all cross products with one level-3 BLAS call. Same results (to
  rounding), `NA` handling, dimnames, errors and warnings for every `use =`
  option; 4-22x faster single-threaded and up to 34x with a multithreaded
  BLAS for p >= 25. `use = "pairwise.complete.obs"` is 5-14x faster and
  recomputes ill-conditioned pairs exactly. Kendall goes to `stats`.
* `bdist()`: drop-in for `dist()` (all six methods, same `NA`/`Inf`
  handling and attributes). Euclidean distances use tiled BLAS products of
  the centred data and recompute near pairs directly: 2-25x on one thread.
  Other methods run a cache-tiled kernel, multithreaded with OpenMP where
  the compiler supports it (`threads`, option `blockqr.threads`): 6-43x on
  8 threads, 1-7x single-threaded. `method = "binary"` works on
  bit-packed rows with popcounts: identical results, 40-330x faster on one
  thread (up to 960x on 8).
* `bscale()`: drop-in for `scale()`, bit-for-bit identical, 6-8x faster.
* `bacf()`: drop-in for `acf()` using zero-padded FFTs (missing values via
  FFTs of the missingness pattern); 2x at lag 128, 29x at lag 1000, 110x at
  lag 5000. `type = "partial"` goes to `pacf()`.
* `bfilter()`: drop-in for `filter(method = "convolution")` with a
  vectorized, optionally multithreaded direct kernel (no FFT, so no
  accuracy loss next to large values): 3-10x on one thread, up to 21x on 8.
* First version prepared for CRAN.
* Arguments are validated: `nb` must be a whole number in 1..4096 and `tol`
  a single finite number (previously bad values were silently coerced, and
  a huge `nb` overflowed in the C code and returned wrong results).
* `bqr_qty()`, `bqr_qy()` and `bqr_coef()` check that the `qr` object's
  `rank` and `qraux` are consistent before calling C.
* With `tol <= 0` and an exact zero on the diagonal of R, `bqr_lm_fit()`
  now back-solves like `dqrsl` (stopping at the zero), matching `.lm.fit()`.
* Complex input to `bqr()` always goes to `base::qr()`.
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
