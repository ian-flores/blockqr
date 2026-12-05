# Blocked QR decomposition with dqrdc2 (LINPACK) semantics

`bqr()` computes the same decomposition as `qr(x, tol, LAPACK = FALSE)`
(R's `dqrdc2`: Householder QR with *limited* column pivoting) with a
blocked, level-3 BLAS algorithm. The result has class `"qr"` with the
same components and storage format (`qr`, `rank`, `qraux`, `pivot`), so
base functions such as [`qr.coef()`](https://rdrr.io/r/base/qr.html),
[`qr.qty()`](https://rdrr.io/r/base/qr.html),
[`qr.Q()`](https://rdrr.io/r/base/qraux.html),
[`qr.R()`](https://rdrr.io/r/base/qraux.html),
[`qr.resid()`](https://rdrr.io/r/base/qr.html) and
[`qr.fitted()`](https://rdrr.io/r/base/qr.html) work on it unchanged.

## Usage

``` r
bqr(
  x,
  tol = 1e-07,
  LAPACK = FALSE,
  ...,
  nb = getOption("blockqr.nb", 32L),
  path = getOption("blockqr.path", "auto"),
  panel = c("level2", "level1")
)
```

## Arguments

- x:

  a numeric matrix (or an object coercible by
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html)). Non-finite
  values are an error, as in [`qr()`](https://rdrr.io/r/base/qr.html).

- tol:

  tolerance for detecting linear dependencies, as in
  [`qr()`](https://rdrr.io/r/base/qr.html).

- LAPACK:

  logical, as in [`qr()`](https://rdrr.io/r/base/qr.html): if `TRUE`,
  use LAPACK via [`base::qr()`](https://rdrr.io/r/base/qr.html) (see
  Details).

- ...:

  further arguments passed to
  [`base::qr()`](https://rdrr.io/r/base/qr.html) when the call is
  forwarded to it, and otherwise ignored, as in
  [`qr()`](https://rdrr.io/r/base/qr.html).

- nb:

  block (panel) size of the blocked algorithm. Defaults to
  `getOption("blockqr.nb", 32)`.

- path:

  `"auto"` (blocked only for large enough problems), `"blocked"` (always
  use the blocked code) or `"base"` (always use
  [`base::qr()`](https://rdrr.io/r/base/qr.html)). The default can be
  set with `options(blockqr.path = ...)`.

- panel:

  `"level2"` (default) applies pending reflectors within a panel with
  `dgemv`; `"level1"` uses `dqrdc2`-style `ddot`/`daxpy` (for
  experiments).

## Value

A list of class `"qr"`, laid out exactly as the value of
`qr(x, LAPACK = FALSE)`.

## Details

Rank and pivot are identical to
[`base::qr()`](https://rdrr.io/r/base/qr.html); `qr[, 1:rank]` and
`qraux[1:rank]` agree to rounding error. Columns beyond the rank hold
cancellation noise in both algorithms and are not comparable.

For small problems blocking does not pay off, and with `path = "auto"`
the call is forwarded to `base::qr(x, tol, LAPACK = FALSE)`; see
[`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)
for the rule. With `LAPACK = TRUE` the call always goes to
`base::qr(x, tol = tol, LAPACK = TRUE, ...)` (LAPACK's `dgeqp3`, which
pivots differently and has no blocked counterpart here).

## See also

[`qr()`](https://rdrr.io/r/base/qr.html),
[`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md),
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md)

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(200 * 20), 200, 20)
x[, 5] <- x[, 1] + x[, 2]          # aliased column
q <- bqr(x, path = "blocked")
q$rank
#> [1] 19
identical(q$pivot, qr(x)$pivot)
#> [1] TRUE
y <- rnorm(200)
all.equal(qr.coef(q, y), qr.coef(qr(x), y))
#> [1] TRUE
```
