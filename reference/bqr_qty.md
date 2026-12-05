# Blocked application of Q and Q^T, and least-squares coefficients

Blocked (compact WY, level-3 BLAS) equivalents of
[`qr.qty()`](https://rdrr.io/r/base/qr.html),
[`qr.qy()`](https://rdrr.io/r/base/qr.html) and
[`qr.coef()`](https://rdrr.io/r/base/qr.html) for a LINPACK-format
decomposition from
[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md) or
`qr(LAPACK = FALSE)`. They use the same reflectors as LINPACK's `dqrsl`:
the first `min(rank, n - 1)`, skipping those with `qraux == 0`. They pay
off for many right-hand sides.

## Usage

``` r
bqr_qty(qr, y, nb = getOption("blockqr.nb", 32L))

bqr_qy(qr, y, nb = getOption("blockqr.nb", 32L))

bqr_coef(qr, y, nb = getOption("blockqr.nb", 32L))
```

## Arguments

- qr:

  a LINPACK-style `"qr"` object.

- y:

  a numeric vector or matrix with `nrow(qr$qr)` rows.

- nb:

  block size. Defaults to `getOption("blockqr.nb", 32)`.

## Value

As the corresponding base function.

## Examples

``` r
x <- matrix(rnorm(500 * 40), 500, 40)
Y <- matrix(rnorm(500 * 10), 500, 10)
q <- bqr(x)
all.equal(bqr_qty(q, Y), qr.qty(q, Y))
#> [1] TRUE
all.equal(bqr_coef(q, Y), qr.coef(q, Y))
#> [1] TRUE
```
