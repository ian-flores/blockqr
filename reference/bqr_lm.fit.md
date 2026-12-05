# Fitter functions for linear models using the blocked QR

Drop-in replacements for
[`stats::lm.fit()`](https://rdrr.io/r/stats/lmfit.html) and
[`stats::lm.wfit()`](https://rdrr.io/r/stats/lmfit.html): same
arguments, same return value. The code is that of R's `stats` package (R
4.5.2, GPL (\>= 2)) with the internal `Cdqrls` call replaced by
[`bqr_lm_fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm_fit.md).
The block size can be set with `options(blockqr.nb = )`, and the
blocked/base dispatch with `options(blockqr.path = )`, see
[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md).

## Usage

``` r
bqr_lm.fit(
  x,
  y,
  offset = NULL,
  method = "qr",
  tol = 1e-07,
  singular.ok = TRUE,
  ...
)

bqr_lm.wfit(
  x,
  y,
  w,
  offset = NULL,
  method = "qr",
  tol = 1e-07,
  wtol = 0,
  singular.ok = TRUE,
  ...
)
```

## Arguments

- x:

  design matrix of dimension `n * p`.

- y:

  vector of observations of length `n`, or a matrix with `n` rows.

- offset:

  (numeric of length `n`). This can be used to specify an *a priori*
  known component to be included in the linear predictor during fitting.

- method:

  currently, only `method = "qr"` is supported.

- tol:

  tolerance for the [`qr`](https://rdrr.io/r/base/qr.html)
  decomposition. Default is 1e-7.

- singular.ok:

  logical. If `FALSE`, a singular model is an error.

- ...:

  currently disregarded.

- w:

  vector of weights (length `n`) to be used in the fitting process for
  the `wfit` functions. Weighted least squares is used with weights `w`,
  i.e., `sum(w * e^2)` is minimized.

- wtol:

  Weights of at most `wtol * sum(w)` are treated as zero, as in the
  `wtol` argument that R-devel adds to
  [`stats::lm.wfit()`](https://rdrr.io/r/stats/lmfit.html); the default
  0 drops only zero weights, as every R version does.

## Value

See [`stats::lm.fit()`](https://rdrr.io/r/stats/lmfit.html).

## Examples

``` r
x <- cbind(1, matrix(rnorm(200 * 5), 200))
y <- rnorm(200)
all.equal(bqr_lm.fit(x, y)$coefficients, lm.fit(x, y)$coefficients)
#> [1] TRUE
w <- runif(200)
all.equal(bqr_lm.wfit(x, y, w)$coefficients, lm.wfit(x, y, w)$coefficients)
#> [1] TRUE
```
