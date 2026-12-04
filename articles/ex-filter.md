# Example: smoothing a long sensor signal with a wide moving average

A vibration sensor records 100 readings a second, so one day of data is
8.64 million values. To see the slow trend under the noise, an engineer
smooths it with a centred moving average a few seconds wide, that is,
hundreds of terms. [`filter()`](https://rdrr.io/r/stats/filter.html)
computes each output with its own loop over the filter terms, so its
cost grows with the width of the filter.
[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
computes blocks of outputs together so the inner loop runs on vector
instructions, and can use several threads. It returns the same `"ts"`
object.

The timings below were produced when this site was built, on a GitHub
Actions runner (a small virtual machine), so treat them as illustrative.
[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
spreads its work over several threads only when the package was built
with OpenMP. The default macOS toolchain builds without it, so there it
runs on one thread.

``` r

library(blockqr)
source("_example-helpers.R")
omp <- .Call(blockqr:::C_has_openmp)
c(OpenMP = omp, cores = parallel::detectCores())
#> OpenMP  cores 
#>      1      4
```

## The data

One simulated day at 100 Hz: a slow daily cycle, a faster machine cycle,
heavy noise, and a few short dropouts where the sensor recorded nothing
(`NA`).

``` r

set.seed(4)
n <- 100 * 60 * 60 * 24
t <- seq_len(n) / 100                       # seconds
signal <- 2 * sin(2 * pi * t / 86400) + 1.5 * sin(2 * pi * t / 300) +
    rnorm(n, sd = 3)
for (start in sample(n - 500, 20)) signal[start + 0:499] <- NA
c(readings = n, missing = sum(is.na(signal)))
#> readings  missing 
#>  8640000    10000
```

## Moving averages of growing width

Each width is timed three times with
[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md),
and with [`filter()`](https://rdrr.io/r/stats/filter.html) three times
for the short filters and once for the slow wide ones.
[`all.equal()`](https://rdrr.io/r/base/all.equal.html) checks the values
and [`identical()`](https://rdrr.io/r/base/identical.html) checks that
the missing outputs (the ends, and windows that touch a dropout) are in
the same places:

``` r

widths <- c(5, 11, 51, 101, 501)
runs <- lapply(widths, function(k) {
    w <- rep(1 / k, k)
    t_base <- ex_time(filter(signal, w), times = if (k <= 11) 3 else 1)
    t_fast <- ex_time(bfilter(signal, w), times = 3)
    a <- attr(t_base, "value"); b <- attr(t_fast, "value")
    data.frame(width = k, base = as.numeric(t_base), fast = as.numeric(t_fast),
               same_values = isTRUE(all.equal(a, b)),
               same_na = identical(is.na(a), is.na(b)))
})
timing <- do.call(rbind, runs)
transform(timing, speedup = round(base / fast, 1))
#>   width   base  fast same_values same_na speedup
#> 1     5  0.171 0.168        TRUE    TRUE     1.0
#> 2    11  0.293 0.168        TRUE    TRUE     1.7
#> 3    51  1.527 0.204        TRUE    TRUE     7.5
#> 4   101  3.122 0.275        TRUE    TRUE    11.4
#> 5   501 16.045 0.781        TRUE    TRUE    20.5
```

``` r

show <- timing[timing$width %in% c(11, 101, 501), ]
ex_time_chart(data.frame(case = sprintf("%d terms", show$width),
                         base = show$base, fast = show$fast),
              title = "Moving average of one day at 100 Hz",
              base_label = "filter()", fast_label = "bfilter()")
```

![Paired horizontal bars of seconds taken by filter() and bfilter() for
centred moving averages of 11, 101 and 501 terms on 8.64 million
readings. The filter() bar grows roughly in proportion to the width; the
bfilter() bar grows much more slowly. Each pair is labelled with the
speedup.](ex-filter_files/figure-html/timing-chart-1.png)

``` r

ex_speedup_chart(data.frame(x = timing$width, speedup = timing$base / timing$fast,
                            group = "bfilter()"),
                 xlab = "filter width (terms)",
                 title = "Speedup by filter width, 8.64 million readings")
```

![Line chart of bfilter() speedup over filter() against the filter
width, on log scales. At 5 terms the speedup is about 1x, because
bfilter() hands filters under 8 terms to filter(). It rises with the
width, to several times faster at 101 and 501
terms.](ex-filter_files/figure-html/speedup-chart-1.png)

The 5-term filter cannot gain: by default
[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
hands filters with fewer than 8 terms to
[`filter()`](https://rdrr.io/r/stats/filter.html), because for very
short filters there is nothing to win. The hand-off costs nothing
measurable, so any difference at 5 terms is timing noise.

## The smoothed signal

A 5-second (501-term) moving average recovers the 5-minute machine cycle
under the noise. The first 20 minutes (every tenth raw reading is
drawn):

``` r

smooth <- bfilter(signal, rep(1 / 501, 501))
first <- seq_len(120000)
raw <- first[first %% 10 == 0]
op <- par(bg = ex_pal$bg, col.axis = ex_pal$muted, fg = ex_pal$muted,
          las = 1, mar = c(4.5, 4, 1, 1), cex.axis = 0.85)
plot(t[raw] / 60, signal[raw], pch = 16, cex = 0.25, col = ex_pal$base,
     ylim = c(-8, 8), xlab = "minutes", ylab = "reading", col.lab = ex_pal$ink)
lines(t[first] / 60, smooth[first], col = ex_pal$fast, lwd = 2.5)
```

![Chart of the first 20 minutes of the signal. Beige points show the raw
noisy readings spread over about plus or minus 8; a dark red line shows
the 501-term moving average, a smooth wave of amplitude about 1.5 that
repeats every 5 minutes.](ex-filter_files/figure-html/plot-1.png)

``` r

par(op)
```

## Stored results with more threads

With OpenMP,
[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
also splits the series over threads. These numbers come from the stored
benchmarks in the package, a series of a million values on a 16-core ARM
server (Google Cloud, Neoverse-V2):

``` r

dir <- system.file("bench", "gcp", "arm", package = "blockqr")
read_filter <- function(file, label) {
    d <- read.csv(file.path(dir, file))
    d <- d[d$kernel == "filter", ]
    data.frame(x = as.numeric(sub(".*k=", "", d$size)), speedup = d$speedup,
               group = label)
}
ex_speedup_chart(rbind(read_filter("misc-1.csv", "1 thread"),
                       read_filter("misc-16.csv", "16 threads")),
                 xlab = "filter width (terms)",
                 title = "Stored results: filter(), 1 million values, ARM server")
```

![Line chart of bfilter() speedup over filter() for a million values
against the filter width (3, 13, 101 and 501 terms), on log scales, from
a 16-core ARM server. With one thread the speedup rises from about 0.7x
at 3 terms to about 4.6x at 501. With 16 threads it rises from about 1x
to about 47x.](ex-filter_files/figure-html/stored-1.png)

The 3-term case there forces the fast kernel; with the default it would
go to [`filter()`](https://rdrr.io/r/stats/filter.html).

## When it does not help

- **Short filters.** Below 8 terms, or below 100,000 units of work
  (length times width),
  [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
  calls [`filter()`](https://rdrr.io/r/stats/filter.html).
- **Recursive filters** (`method = "recursive"`, an autoregression) are
  passed to [`filter()`](https://rdrr.io/r/stats/filter.html). Each
  output depends on the previous one, so they cannot be computed in
  blocks.
- **Very wide smooth kernels.** For filters of many thousands of terms a
  Fourier-transform convolution (for example
  [`stats::convolve()`](https://rdrr.io/r/stats/convolve.html)) is
  faster still.
  [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
  does not use one, because it loses accuracy next to large values, and
  [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
  matches [`filter()`](https://rdrr.io/r/stats/filter.html) to rounding
  error.
