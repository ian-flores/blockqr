# Example: autocorrelation of long MCMC chains

A Bayesian model has been sampled with four long MCMC chains, and one
parameter mixes slowly. Its effective sample size, the number of
independent draws the chains are worth, comes from the chain’s
autocorrelation summed over lags until it dies out. For a slowly mixing
chain that means thousands of lags.
[`acf()`](https://rdrr.io/r/stats/acf.html) computes each lag with its
own pass over the data, so the cost grows with the number of lags.
[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) gets
all lags at once from fast Fourier transforms and returns the same
`"acf"` object. The same applies to long sensor or tick series at many
lags.

The timings below were produced when this site was built, on a GitHub
Actions runner (a small virtual machine), so treat them as illustrative.
[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) does
not use threads, so OpenMP makes no difference here.

``` r

library(blockqr)
library(tibble)
source("_example-helpers.R")
```

## The chains

Simulated draws for one slowly mixing parameter: four chains, each an
autoregressive series with coefficient 0.995. For such a series the
autocorrelation at lag `k` is `0.995^k`, so it takes about a thousand
lags to fade, and the true effective sample size is the chain length
divided by `(1 + 0.995) / (1 - 0.995) = 399`.

``` r

set.seed(9)
ar_chain <- function(n, phi = 0.995)
    as.numeric(filter(rnorm(n), phi, method = "recursive"))
chains <- function(n)
    tibble(chain_1 = ar_chain(n), chain_2 = ar_chain(n),
           chain_3 = ar_chain(n), chain_4 = ar_chain(n))
chains(100000)
#> # A tibble: 100,000 × 4
#>    chain_1 chain_2 chain_3 chain_4
#>      <dbl>   <dbl>   <dbl>   <dbl>
#>  1  -0.767   1.10  -0.287  -1.08  
#>  2  -1.58   -0.593 -0.705  -1.69  
#>  3  -1.71   -2.48  -1.35   -0.948 
#>  4  -1.98   -3.45  -0.636  -2.29  
#>  5  -1.54   -3.54   0.158  -2.25  
#>  6  -2.72   -4.06  -0.0999  0.0946
#>  7  -1.51   -3.66   0.997  -0.952 
#>  8  -1.52   -4.29   0.778   0.222 
#>  9  -1.76   -3.76   0.141   0.853 
#> 10  -2.11   -3.19   0.554  -0.119 
#> # ℹ 99,990 more rows
```

The effective sample size uses Geyer’s initial positive sequence: add
the autocorrelations in consecutive pairs and stop at the first pair
whose sum is negative.

``` r

ess_one <- function(rho, n) {
    k <- length(rho) %/% 2
    pairs <- rho[seq(1, 2 * k, 2)] + rho[seq(2, 2 * k, 2)]
    stop_at <- which(pairs <= 0)[1]
    if (is.na(stop_at)) stop("lag.max too small: autocorrelation not yet negative")
    tau <- -1 + 2 * sum(pairs[seq_len(stop_at - 1)])
    n / tau
}
ess <- function(draws, lag.max, acf_fun) {
    sum(sapply(draws, function(chain) {
        rho <- acf_fun(chain, lag.max = lag.max, plot = FALSE)$acf[, 1, 1]
        ess_one(rho, length(chain))
    }))
}
```

## Effective sample size at growing chain length

With 2,000 lags, for four chains of 100,000, 200,000 and 400,000 draws.
[`acf()`](https://rdrr.io/r/stats/acf.html) runs once per size and
[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) three
times:

``` r

lengths <- c(100000, 200000, 400000)
runs <- lapply(lengths, function(n) {
    draws <- chains(n)
    t_base <- ex_time(ess(draws, 2000, acf), times = 1)
    t_fast <- ex_time(ess(draws, 2000, bacf), times = 3)
    tibble(case     = sprintf("4 x %s draws", format(n, big.mark = ",", scientific = FALSE)),
           base     = as.numeric(t_base),
           fast     = as.numeric(t_fast),
           speedup  = round(base / fast),
           ess_acf  = round(attr(t_base, "value")),
           ess_bacf = round(attr(t_fast, "value")),
           ess_true = round(4 * n / 399))
})
timing <- do.call(rbind, runs)
timing
#> # A tibble: 3 × 7
#>   case               base   fast speedup ess_acf ess_bacf ess_true
#>   <chr>             <dbl>  <dbl>   <dbl>   <dbl>    <dbl>    <dbl>
#> 1 4 x 100,000 draws 0.664 0.0390      17    1008     1008     1003
#> 2 4 x 200,000 draws 1.34  0.0590      23    2111     2111     2005
#> 3 4 x 400,000 draws 2.68  0.134       20    3985     3985     4010
```

Both functions give the same effective sample size, close to the true
value. The autocorrelations themselves agree to rounding error:

``` r

draws <- chains(100000)
all.equal(acf(draws$chain_1, lag.max = 2000, plot = FALSE)$acf,
          bacf(draws$chain_1, lag.max = 2000, plot = FALSE)$acf)
#> [1] TRUE
```

``` r

ex_time_chart(timing[, c("case", "base", "fast")],
              title = "Effective sample size of 4 chains, 2,000 lags",
              base_label = "acf()", fast_label = "bacf()")
```

![Paired horizontal bars of seconds taken to compute the effective
sample size of four chains with acf() and with bacf(), at 2,000 lags,
for chains of 100,000, 200,000 and 400,000 draws. The acf() bars grow
with chain length while the bacf() bars stay very short. Each pair is
labelled with the speedup.](ex-acf_files/figure-html/timing-chart-1.png)

## How many lags?

The cost of [`acf()`](https://rdrr.io/r/stats/acf.html) grows with the
number of lags; the cost of
[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
hardly does. With few lags the fixed cost of the Fourier transform makes
[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
slower, so by default (`path = "auto"`) it hands anything under 128 lags
to [`acf()`](https://rdrr.io/r/stats/acf.html). This chart times one
chain of a million draws at several lag counts, with the default and
with the FFT forced (`path = "blocked"`):

``` r

x <- ar_chain(1e6)
lag_counts <- c(16, 64, 256, 1000, 4000)
lag_runs <- lapply(lag_counts, function(L) {
    times <- if (L >= 1000) 1 else 3
    t_base <- ex_time(acf(x, lag.max = L, plot = FALSE), times = times)
    t_auto <- ex_time(bacf(x, lag.max = L, plot = FALSE), times = 3)
    t_fft  <- ex_time(bacf(x, lag.max = L, plot = FALSE, path = "blocked"), times = 3)
    tibble(lags = L, base = as.numeric(t_base), auto = as.numeric(t_auto),
           fft = as.numeric(t_fft))
})
lag_timing <- do.call(rbind, lag_runs)
lag_timing
#> # A tibble: 5 × 4
#>    lags   base   auto    fft
#>   <dbl>  <dbl>  <dbl>  <dbl>
#> 1    16 0.0290 0.0290 0.120 
#> 2    64 0.0690 0.0700 0.136 
#> 3   256 0.227  0.111  0.1000
#> 4  1000 0.839  0.0990 0.0970
#> 5  4000 3.31   0.1000 0.101
```

``` r

ex_speedup_chart(rbind(
    tibble(x = lag_timing$lags, speedup = lag_timing$base / lag_timing$auto,
           group = "default (auto)"),
    tibble(x = lag_timing$lags, speedup = lag_timing$base / lag_timing$fft,
           group = "FFT forced")),
    xlab = "lags (lag.max)", title = "One chain of 1,000,000 draws")
```

![Line chart of bacf() speedup over acf() for one chain of a million
draws against the number of lags, on log scales. With the FFT forced the
speedup is well below 1x at 16 lags, about 1x at 64, and rises to over
10x at 1,000 lags and about 50x at 4,000. With the default automatic
path it stays at about 1x under 128 lags and then follows the FFT
line.](ex-acf_files/figure-html/lags-chart-1.png)

Below 128 lags the hand-off to
[`acf()`](https://rdrr.io/r/stats/acf.html) costs nothing measurable.
From a few hundred lags on, the gain is large and keeps growing.

## When it does not help

- **Few lags.** The default `lag.max` of
  [`acf()`](https://rdrr.io/r/stats/acf.html) is `10 * log10(n)`, 60
  lags for a million draws. Below 128 lags
  [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
  simply calls [`acf()`](https://rdrr.io/r/stats/acf.html), so there is
  no gain, and no loss either.
- **Short series.** For a few thousand points
  [`acf()`](https://rdrr.io/r/stats/acf.html) is already fast.
- **Partial autocorrelation.** `type = "partial"` is passed to
  [`pacf()`](https://rdrr.io/r/stats/acf.html).
- **Exact bits.**
  [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
  agrees with [`acf()`](https://rdrr.io/r/stats/acf.html) to rounding
  error (about `1e-15`), not bit for bit. That does not matter for any
  statistical use, but a test that compares with
  [`identical()`](https://rdrr.io/r/base/identical.html) would fail.
- **Memory.** The Fourier transforms need a padded copy of each series,
  so [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
  uses up to about twice as much memory as
  [`acf()`](https://rdrr.io/r/stats/acf.html).
