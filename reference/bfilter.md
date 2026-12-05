# Fast linear filtering (moving averages and convolutions)

`bfilter()` has the same interface and returns the same `"ts"` object as
[`stats::filter()`](https://rdrr.io/r/stats/filter.html). For
`method = "convolution"` it computes a block of outputs at once so the
inner loop vectorizes, finds windows that contain `NA` or `NaN` with a
running count instead of testing every term, and spreads the work over
`threads` threads where the compiler supports OpenMP. Each output still
sums the filter terms in base R's order, so results agree with
[`stats::filter()`](https://rdrr.io/r/stats/filter.html) to rounding
error with the same `NA` positions. (A fast Fourier transform would be
faster still for long filters but loses accuracy next to large values,
so it is not used.)

## Usage

``` r
bfilter(
  x,
  filter,
  method = c("convolution", "recursive"),
  sides = 2L,
  circular = FALSE,
  init = NULL,
  threads = getOption("blockqr.threads"),
  path = getOption("blockqr.path", "auto")
)
```

## Arguments

- x:

  a univariate or multivariate time series.

- filter:

  a vector of filter coefficients in reverse time order (as for AR or MA
  coefficients).

- method:

  Either `"convolution"` or `"recursive"` (and can be abbreviated). If
  `"convolution"` a moving average is used: if `"recursive"` an
  autoregression is used.

- sides:

  for convolution filters only. If `sides = 1` the filter coefficients
  are for past values only; if `sides = 2` they are centered around
  lag 0. In that case the length of the filter should be odd, but if it
  is even, more of the filter is forward in time than backward. As in
  [`stats::filter()`](https://rdrr.io/r/stats/filter.html).

- circular:

  for convolution filters only. If `TRUE`, wrap the filter around the
  ends of the series, otherwise assume external values are missing
  (`NA`).

- init:

  for recursive filters only. Specifies the initial values of the time
  series just prior to the start value, in reverse time order. The
  default is a set of zeros.

- threads:

  Number of threads (ignored without OpenMP). Defaults to
  `getOption("blockqr.threads")`, or else the number of physical cores.

- path:

  `"auto"` (default) uses the fast kernel when the filter has at least
  `getOption("blockqr.filter_min_len", 8)` coefficients and
  `NROW(x) * length(filter) >= getOption("blockqr.filter_work_min", 1e5)`,
  and [`stats::filter()`](https://rdrr.io/r/stats/filter.html)
  otherwise; `"blocked"` and `"base"` force one or the other. Defaults
  to `getOption("blockqr.path", "auto")`.

## Value

As for [`stats::filter()`](https://rdrr.io/r/stats/filter.html).

## Details

Series containing `Inf` and `method = "recursive"` are passed to
[`stats::filter()`](https://rdrr.io/r/stats/filter.html).

## See also

[`stats::filter()`](https://rdrr.io/r/stats/filter.html)

## Examples

``` r
x <- rnorm(1e5)
all.equal(bfilter(x, rep(1 / 101, 101), threads = 2),
          stats::filter(x, rep(1 / 101, 101)))
#> [1] TRUE
```
