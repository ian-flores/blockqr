# Changelog

## blockqr 0.1.0

- First version prepared for CRAN.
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
