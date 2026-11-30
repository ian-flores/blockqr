# blockqr 0.1.0

* First version prepared for CRAN.
* `bqr()`: blocked Householder QR with `dqrdc2` limited-pivoting semantics
  (rank and pivot identical to `qr(LAPACK = FALSE)`), automatic fallback
  to `base::qr()` for small problems (`path`, `bqr_use_blocked()`).
* `bqr_qty()`, `bqr_qy()`, `bqr_coef()`: blocked application of Q, Q^T.
* `bqr_lm_fit()`, `bqr_lm.fit()`, `bqr_lm.wfit()`: `.lm.fit()`,
  `lm.fit()`, `lm.wfit()` equivalents.
* `blm()`: `lm()` equivalent returning a genuine `"lm"` object.
* `bqr_glm.fit()`: fitting method for `glm(method = bqr_glm.fit)`.
