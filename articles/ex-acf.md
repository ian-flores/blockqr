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
chains <- function(n, m = 4, phi = 0.995)
    replicate(m, as.numeric(filter(rnorm(n), phi, method = "recursive")))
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
    sum(apply(draws, 2, function(chain) {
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
    data.frame(case = sprintf("4 x %s draws", format(n, big.mark = ",", scientific = FALSE)),
               base = as.numeric(t_base), fast = as.numeric(t_fast),
               ess_acf = round(attr(t_base, "value")),
               ess_bacf = round(attr(t_fast, "value")),
               ess_true = round(4 * n / 399))
})
timing <- do.call(rbind, runs)
transform(timing, speedup = round(base / fast))
#>                case  base  fast ess_acf ess_bacf ess_true speedup
#> 1 4 x 100,000 draws 0.776 0.052    1099     1099     1003      15
#> 2 4 x 200,000 draws 1.522 0.089    2055     2055     2005      17
#> 3 4 x 400,000 draws 3.066 0.203    3912     3912     4010      15
```

Both functions give the same effective sample size, close to the true
value. The autocorrelations themselves agree to rounding error:

``` r

draws <- chains(100000)
all.equal(acf(draws[, 1], lag.max = 2000, plot = FALSE)$acf,
          bacf(draws[, 1], lag.max = 2000, plot = FALSE)$acf)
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

x <- chains(1e6, m = 1)[, 1]
lag_counts <- c(16, 64, 256, 1000, 4000)
lag_runs <- lapply(lag_counts, function(L) {
    times <- if (L >= 1000) 1 else 3
    t_base <- ex_time(acf(x, lag.max = L, plot = FALSE), times = times)
    t_auto <- ex_time(bacf(x, lag.max = L, plot = FALSE), times = 3)
    t_fft  <- ex_time(bacf(x, lag.max = L, plot = FALSE, path = "blocked"), times = 3)
    data.frame(lags = L, base = as.numeric(t_base), auto = as.numeric(t_auto),
               fft = as.numeric(t_fft))
})
lag_timing <- do.call(rbind, lag_runs)
lag_timing
#>   lags  base  auto   fft
#> 1   16 0.037 0.036 0.121
#> 2   64 0.083 0.082 0.130
#> 3  256 0.265 0.130 0.133
#> 4 1000 0.971 0.131 0.124
#> 5 4000 3.810 0.183 0.136
```

``` r

ex_speedup_chart(rbind(
    data.frame(x = lag_timing$lags, speedup = lag_timing$base / lag_timing$auto,
               group = "default (auto)"),
    data.frame(x = lag_timing$lags, speedup = lag_timing$base / lag_timing$fft,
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
