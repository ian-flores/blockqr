# Changelog

## blockqr 0.1.0

- First version prepared for CRAN.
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
