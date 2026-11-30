# blockqr 0.1.0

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
