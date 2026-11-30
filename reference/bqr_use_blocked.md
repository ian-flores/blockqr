# Decide whether the blocked algorithm is used

With `path = "auto"`,
[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md),
[`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md),
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) and
[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
use the blocked algorithm only when `p >= p_min` (default 64) and
`n * p^2 >= work_min` (default 2e8); otherwise they forward to the
unblocked base R code ([`qr()`](https://rdrr.io/r/base/qr.html),
[`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html)), which is as fast or
faster there. The defaults come from the package benchmarks
(`system.file("bench", "RESULTS.md", package = "blockqr")`) and can be
changed with `options(blockqr.p_min = , blockqr.work_min = )`.

## Usage

``` r
bqr_use_blocked(
  n,
  p,
  p_min = getOption("blockqr.p_min", 64),
  work_min = getOption("blockqr.work_min", 2e+08)
)
```

## Arguments

- n, p:

  number of rows and columns.

- p_min, work_min:

  thresholds, see Details.

## Value

`TRUE` or `FALSE`.

## Examples

``` r
bqr_use_blocked(100, 5)
#> [1] FALSE
bqr_use_blocked(1e4, 200)
#> [1] TRUE
```
