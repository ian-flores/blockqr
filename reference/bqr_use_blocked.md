# Decide whether the blocked algorithm is used

With `path = "auto"`,
[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md),
[`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md),
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) and
[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
use the blocked algorithm only when `p >= p_min` and `n >= p_min`
(default 64), `n * p^2 >= work_min` (default 2e8), and either
`n / p <= tall_max` or `p >= tall_p_min` (default 300); otherwise they
forward to the unblocked base R code
([`qr()`](https://rdrr.io/r/base/qr.html),
[`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html)), which is as fast or
faster there. They also forward everything when `fast_blas` is `FALSE`.

## Usage

``` r
bqr_use_blocked(
  n,
  p,
  p_min = getOption("blockqr.p_min", 64),
  work_min = getOption("blockqr.work_min", 2e+08),
  tall_max = getOption("blockqr.tall_max", .tall_max_default()),
  tall_p_min = getOption("blockqr.tall_p_min", 300),
  fast_blas = getOption("blockqr.fast_blas", !.blas_is_reference())
)
```

## Arguments

- n, p:

  number of rows and columns.

- p_min, work_min, tall_max, tall_p_min:

  thresholds, see Details.

- fast_blas:

  `TRUE` if the BLAS is an optimized one; see Details.

## Value

`TRUE` or `FALSE`.

## Details

The blocked algorithm does most of its work in level-3 BLAS calls, so it
needs an optimized BLAS. With R's reference BLAS (the default on Windows
and in CRAN's macOS build, and Debian/Ubuntu's `libblas3`) those calls
are plain loops, and in the package benchmarks the blocked QR was
0.6-0.9x the speed of base R and the least-squares fit 0.4-0.8x, at
every size tried. `fast_blas` defaults to `FALSE` when the loaded BLAS
looks like the reference one: R's `Rblas` or a netlib `libblas` that
reports no threads, and on Windows any BLAS, since there it cannot be
identified. If you replaced `Rblas.dll` with an optimized build, set
`options(blockqr.fast_blas = TRUE)`.
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) and
the other functions do not depend on this and stay fast with the
reference BLAS. An R built with its internal BLAS linked into `libR`
(configure option `--disable-BLAS-shlib`), which reports `libR` as the
BLAS, is treated as reference too. A known limitation: FlexiBLAS is
always treated as optimized, even when its `NETLIB` backend is selected;
in that case set `options(blockqr.fast_blas = FALSE)`.

The `tall_max` condition matters most on Linux with a multithreaded
BLAS. There the BLAS speeds up base R's column-at-a-time code, while the
blocked algorithm's many small BLAS calls gain little from threads, so
on very tall, moderately wide matrices the two are even. On 16-core
Linux servers with OpenBLAS the blocked least-squares fit was 1.02-1.3x
faster up to `n / p = 300`, about even at 400 and up to 1.7x *slower*
above that with fewer than 300 columns (0.90x at 100,000 x 200), while
from 300 columns it was faster at every height measured (1.2-3.8x, up to
`n / p = 3,333`). The default `tall_max` is therefore 300 on Linux when
the BLAS reports more than one thread (detected for OpenBLAS, FlexiBLAS,
MKL and BLIS). The BLAS thread count is read on every call, so changing
it at run time (e.g. with `RhpcBLASctl::blas_set_num_threads()`) takes
effect.

On macOS the default `tall_max` is 10,000, with any number of BLAS
threads. On an Apple M1 Pro with OpenBLAS, 100-column QR, least-squares
and logistic fits were 1.1-1.3x faster blocked at `n / p = 10,000`
(1,000,000 rows), but at 20,000 the logistic fit was 0.8x; with 64
columns the blocked code was 0.4-1.0x at `n / p` of 15,625 and above
(`inst/bench/tall-grid-mac-1.csv` and `tall-grid-mac-all.csv`). No
matrix with 200 to 299 columns was timed above `n / p = 5,000`.
Elsewhere (Windows, Linux with one BLAS thread or an unknown count) the
default is `Inf`.

The defaults come from the package benchmarks
(`system.file("bench", "RESULTS.md", package = "blockqr")`) and can be
changed with
`options(blockqr.p_min = , blockqr.work_min = , blockqr.tall_max = , blockqr.tall_p_min = , blockqr.fast_blas = )`.

## Examples

``` r
bqr_use_blocked(100, 5, fast_blas = TRUE)                    # small: base R
#> [1] FALSE
bqr_use_blocked(1e4, 200, fast_blas = TRUE)                  # blocked
#> [1] TRUE
bqr_use_blocked(1e6, 200, tall_max = 300, fast_blas = TRUE)  # very tall: base R
#> [1] FALSE
bqr_use_blocked(1e6, 500, tall_max = 300, fast_blas = TRUE)  # wide enough: blocked
#> [1] TRUE
bqr_use_blocked(1e4, 200, fast_blas = FALSE)                 # reference BLAS: base R
#> [1] FALSE
```
