# Fast distance matrices

`bdist()` has the same interface and return value as
[`stats::dist()`](https://rdrr.io/r/stats/dist.html): a `"dist"` object
with the same attributes, the same per-pair handling of missing and
infinite values, and the same rescaling when some coordinates are
missing. It is faster because the data are transposed once so each
observation is contiguous in memory, pairs are computed in cache-sized
tiles, and the work is spread over `threads` threads where the compiler
supports OpenMP.

## Usage

``` r
bdist(
  x,
  method = "euclidean",
  diag = FALSE,
  upper = FALSE,
  p = 2,
  threads = getOption("blockqr.threads"),
  path = getOption("blockqr.path", "auto")
)
```

## Arguments

- x:

  a numeric matrix, data frame or `"dist"` object.

- method:

  the distance measure to be used. This must be one of `"euclidean"`,
  `"maximum"`, `"manhattan"`, `"canberra"`, `"binary"` or `"minkowski"`.
  Any unambiguous substring can be given.

- diag:

  logical value indicating whether the diagonal of the distance matrix
  should be printed by `print.dist`.

- upper:

  logical value indicating whether the upper triangle of the distance
  matrix should be printed by `print.dist`.

- p:

  The power of the Minkowski distance.

- threads:

  Number of threads for the direct kernels (ignored if the package was
  built without OpenMP support). Defaults to
  `getOption("blockqr.threads")`, or else the number of physical cores.

- path:

  `"auto"` (default) uses the fast kernels when
  `nrow(x)^2 * ncol(x) >= getOption("blockqr.dist_work_min", 1e6)` and
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) otherwise;
  `"blocked"` and `"base"` force one or the other. Defaults to
  `getOption("blockqr.path", "auto")`.

## Value

An object of class `"dist"`, see
[`stats::dist()`](https://rdrr.io/r/stats/dist.html). The `call`
attribute records the call to `bdist()`.

## Details

For `method = "euclidean"` on data without `Inf` and with at least
`getOption("blockqr.dist_gram_min")` columns (default 2, or when running
multithreaded with OpenMP 300 on Linux on ARM64 and 1000 elsewhere, from
benchmarks on 16-core servers; with threads the direct kernel is faster
below that), inner products come from blocks of a level-3 BLAS matrix
product of the column-centered data. With `NA` or `NaN` values, the
per-pair sums over the coordinates present in both observations, and
their number, come from products with the missingness pattern too, and
the result is rescaled exactly as
[`stats::dist()`](https://rdrr.io/r/stats/dist.html) does. The shortcut
loses accuracy when two observations are much closer to each other than
to the column means, so every such pair (squared distance below 1/64 of
the sum of the two squared norms) is recomputed directly. Results agree
with [`stats::dist()`](https://rdrr.io/r/stats/dist.html) to rounding
error; the direct kernel, used otherwise, gives its exact bits. Because
the default cutoff depends on the thread count, the same Euclidean call
can take the Gram path on one thread and the direct kernel on several,
so its last bits can differ between thread counts. For a given path,
every thread count gives identical results; fix `blockqr.dist_gram_min`
(e.g. `Inf` for exact base R bits) to make them independent of
`threads`.

`method = "binary"` on data containing `Inf` is passed to
[`stats::dist()`](https://rdrr.io/r/stats/dist.html), which warns once
per non-finite value.

## See also

[`stats::dist()`](https://rdrr.io/r/stats/dist.html)

## Examples

``` r
x <- matrix(rnorm(500 * 20), 500, 20)
all.equal(bdist(x, threads = 2), dist(x), check.attributes = FALSE)
#> [1] TRUE
all.equal(bdist(x, "manhattan", threads = 2), dist(x, "manhattan"),
          check.attributes = FALSE)
#> [1] TRUE
```
