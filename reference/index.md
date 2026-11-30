# Package index

## Model fitting

Drop-in replacements for [`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html) fitting.

- [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) : Fit
  linear models with the blocked QR

- [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
  : Fitter function for GLMs using the blocked QR

- [`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md)
  [`bqr_lm.wfit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md)
  : Fitter functions for linear models using the blocked QR

- [`bqr_lm_fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm_fit.md)
  :

  Least-squares fit with the blocked QR (a
  [`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html) equivalent)

## QR decomposition

- [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md) :
  Blocked QR decomposition with dqrdc2 (LINPACK) semantics
- [`bqr_qty()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
  [`bqr_qy()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
  [`bqr_coef()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
  : Blocked application of Q and Q^T, and least-squares coefficients

## Configuration

- [`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)
  : Decide whether the blocked algorithm is used
- [`blockqr`](https://ian-flores.github.io/blockqr/reference/blockqr-package.md)
  [`blockqr-package`](https://ian-flores.github.io/blockqr/reference/blockqr-package.md)
  : blockqr: Blocked Householder QR Compatible with R's LINPACK 'dqrdc2'
