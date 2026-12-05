# Fast auto- and cross-correlation via the FFT

`bacf()` has the same interface and returns the same `"acf"` object as
[`stats::acf()`](https://rdrr.io/r/stats/acf.html). Base R forms every
lag with a direct sum, which costs `O(n * lag.max)` per pair of series;
`bacf()` gets all lags at once from zero-padded fast Fourier transforms,
`O(n log n)`. With `na.action = na.pass`, the number of usable pairs at
each lag (which base R uses as the divisor) is obtained the same way
from the missingness pattern, so missing values are handled exactly as
in base R.

## Usage

``` r
bacf(
  x,
  lag.max = NULL,
  type = c("correlation", "covariance", "partial"),
  plot = TRUE,
  na.action = na.fail,
  demean = TRUE,
  ...,
  path = getOption("blockqr.path", "auto")
)
```

## Arguments

- x:

  A univariate or multivariate numeric time series object, numeric
  vector or numeric matrix, as for
  [`stats::acf()`](https://rdrr.io/r/stats/acf.html).

- lag.max:

  maximum lag at which to calculate the . Default is
  \\10\log\_{10}(N/m)\\ where \\N\\ is the number of observations and
  \\m\\ the number of series. Will be automatically limited to one less
  than the number of observations in the series.

- type:

  character string giving the type of to be computed. Allowed values are
  `"correlation"` (the default), `"covariance"` or `"partial"`. Will be
  partially matched.

- plot:

  logical. If `TRUE` (the default) the is plotted.

- na.action:

  function to be called to handle missing values. `na.pass` can be used.

- demean:

  logical. Should the covariances be about the sample means?

- ...:

  further arguments to be passed to `plot.acf`.

- path:

  `"auto"` (default) uses the FFT when
  `lag.max >= .opt_num("blockqr.acf_fft_min_lag", 128)` and
  [`stats::acf()`](https://rdrr.io/r/stats/acf.html) otherwise;
  `"blocked"` and `"base"` force one or the other. Defaults to
  `getOption("blockqr.path", "auto")`.

## Value

As for [`stats::acf()`](https://rdrr.io/r/stats/acf.html).

## Details

Values agree with [`stats::acf()`](https://rdrr.io/r/stats/acf.html) to
rounding error (absolute differences of order `1e-15` relative to the
lag-0 value), not bit for bit. `type = "partial"` is passed to
[`stats::pacf()`](https://rdrr.io/r/stats/acf.html), and series
containing `Inf` or values whose squares overflow to
[`stats::acf()`](https://rdrr.io/r/stats/acf.html), because the FFT
would spread such values over every lag.

## See also

[`stats::acf()`](https://rdrr.io/r/stats/acf.html)

## Examples

``` r
x <- arima.sim(list(ar = 0.7), 1e4)
a <- bacf(x, lag.max = 500, plot = FALSE)
all.equal(a$acf, acf(x, lag.max = 500, plot = FALSE)$acf)
#> [1] TRUE
```
