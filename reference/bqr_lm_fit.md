# Least-squares fit with the blocked QR (a `.lm.fit()` equivalent)

`bqr_lm_fit()` returns the same list as
[`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html) (the C routine
`Cdqrls` used by [`lm.fit()`](https://rdrr.io/r/stats/lmfit.html) and
[`glm.fit()`](https://rdrr.io/r/stats/glm.html)): `qr`, `coefficients`
(in pivoted order, zero beyond the rank), `residuals`, `effects`,
`rank`, `pivot`, `qraux`, `tol` and `pivoted`.

## Usage

``` r
bqr_lm_fit(
  x,
  y,
  tol = 1e-07,
  nb = getOption("blockqr.nb", 32L),
  path = getOption("blockqr.path", "auto")
)
```

## Arguments

- x:

  design matrix (finite values only).

- y:

  response vector or matrix (finite values only).

- tol:

  tolerance for the rank decision.

- nb:

  block size. Defaults to `getOption("blockqr.nb", 32)`.

- path:

  see [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md).

## Value

A list, see Description.

## Examples

``` r
x <- cbind(1, matrix(rnorm(300 * 10), 300))
y <- rnorm(300)
z <- bqr_lm_fit(x, y, path = "blocked")
all.equal(z$coefficients, .lm.fit(x, y)$coefficients)
#> [1] TRUE
```
