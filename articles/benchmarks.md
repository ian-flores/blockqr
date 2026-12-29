# Benchmarks

Speedup is base R’s time divided by `blockqr`’s on the same machine, so
2x means half the time. Three machines, all with OpenBLAS: an Apple
Silicon Mac, and two 16-core Linux servers, one ARM and one x86. Each
figure is the median of at least three runs.

## One thread

![Dot plot of blockqr's speedup over base R on one thread for eight
tasks on three machines, on a log scale. Every point is to the right of
the 1x line. Model fits are about 2x, qr() is 3.2x to 5.9x, and cor()
and dist() gain the most, up to 157x for cor() on the ARM
server.](benchmarks_files/figure-html/one-thread-1.png)

## One thread and all cores

| task | Mac, 1 thread | Mac, all cores | ARM, 1 thread | ARM, all cores | x86, 1 thread | x86, all cores |
|:---|---:|---:|---:|---:|---:|---:|
| lm(), 100,000 x 200 | 1.8x | 5.0x | 1.7x | 1.2x | 1.7x | 1.2x |
| glm() logistic, 100,000 x 200 | 1.7x | 4.7x | 1.9x | 1.0x | 1.5x | 1.0x |
| qr(), 100,000 x 1,000 | 3.2x | 17x | 4.3x | 4.5x | 5.9x | 4.2x |
| cor(), 10,000 x 500 | 19x | 30x | 157x | 186x | 17x | 23x |
| dist(), 3,000 x 500 | 25x | 72x | 14x | 66x | 33x | 44x |
| scale(), 20,000 x 500 | 8.2x | 7.2x | 1.8x | 1.8x | 4.3x | 4.2x |
| acf(), 100,000 values, 1,000 lags | 29x | 23x | 7.9x | 7.7x | 8.1x | 8.1x |
| filter(), 1,000,000 values, 101 terms | 8.3x | 12x | 4.0x | 19x | 3.2x | 12x |

Three things explain most of the differences between machines:

- **[`cor()`](https://rdrr.io/r/stats/cor.html) on the ARM server.**
  Base R sums in `long double`, which ARM Linux computes in software, so
  base R is very slow there. `blockqr` uses compensated double-precision
  sums, which are as accurate.
- **Model fits with all cores on Linux.** Base R’s
  [`qr()`](https://rdrr.io/r/base/qr.html) gets faster with BLAS threads
  on Linux and slower on the Mac. For a fit as tall and narrow as
  100,000 x 200 the two are about even on Linux (the table forces the
  blocked code to show this), so by default `blockqr` hands such fits to
  base R there. See
  [`?bqr_use_blocked`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)
  for the rule.
- **[`dist()`](https://rdrr.io/r/stats/dist.html) and
  [`filter()`](https://rdrr.io/r/stats/filter.html) with all cores**
  need a build with OpenMP. The default macOS toolchain has none, so
  there they run on one thread; the Mac figures here come from a gcc
  build with 8 threads.

## By number of rows

The same tasks on the Mac at each size from 1,000 rows up, with the
default settings a user gets. A dot marks a size that was not run
because it does not fit in this Mac’s 16 GB of memory.
[`dist()`](https://rdrr.io/r/stats/dist.html) stops earliest because it
returns rows² / 2 distances. At each size base R and `blockqr` were
timed in turn on the same data, three times or more, and the table
compares the median times.

One thread:

| task                        |   1K |  10K | 100K |   1M |  10M | 100M |
|:----------------------------|-----:|-----:|-----:|-----:|-----:|-----:|
| lm(), 100 columns           | 1.0x | 1.0x | 1.3x | 1.3x |    . |    . |
| glm() logistic, 100 columns | 1.0x | 1.0x | 1.2x | 1.0x |    . |    . |
| qr(), 100 columns           | 1.0x | 1.0x | 1.4x | 1.3x |    . |    . |
| cor(), 100 columns          | 7.1x | 8.0x | 8.0x | 8.1x |    . |    . |
| dist(), 100 columns         |  13x |  19x |    . |    . |    . |    . |
| scale(), 10 columns         | 6.4x | 6.6x | 7.4x | 6.8x | 7.7x |    . |
| acf(), 1,000 lags           | 3.7x |  17x |  21x |  14x | 7.7x |    . |
| filter(), 101 terms         | 3.0x | 6.7x | 7.9x | 7.6x | 7.4x | 7.6x |

All cores (10 BLAS threads; this build has no OpenMP, so
[`filter()`](https://rdrr.io/r/stats/filter.html),
[`acf()`](https://rdrr.io/r/stats/acf.html) and
[`scale()`](https://rdrr.io/r/base/scale.html) still run on one thread):

| task                        |   1K |  10K | 100K |   1M |  10M | 100M |
|:----------------------------|-----:|-----:|-----:|-----:|-----:|-----:|
| lm(), 100 columns           | 1.0x | 1.0x | 5.2x | 1.2x |    . |    . |
| glm() logistic, 100 columns | 1.0x | 1.0x | 4.3x | 1.1x |    . |    . |
| qr(), 100 columns           | 1.0x | 1.0x | 6.0x | 1.3x |    . |    . |
| cor(), 100 columns          | 7.0x | 7.9x | 7.9x | 8.3x |    . |    . |
| dist(), 100 columns         |  26x |  38x |    . |    . |    . |    . |
| scale(), 10 columns         | 6.3x | 6.6x | 7.3x | 6.8x | 8.4x |    . |
| acf(), 1,000 lags           | 3.6x |  17x |  20x |  14x | 7.6x |    . |
| filter(), 101 terms         | 2.9x | 6.7x | 7.6x | 7.6x | 7.6x | 7.4x |

- [`lm()`](https://rdrr.io/r/stats/lm.html),
  [`glm()`](https://rdrr.io/r/stats/glm.html) and
  [`qr()`](https://rdrr.io/r/base/qr.html) show 1.0x up to 10,000 rows
  because fits that small are passed to base R.
- At 1,000,000 rows the model fits gain little (1.0x to 1.3x): with 100
  columns a fit this tall has little for the blocked code to work on.
  The examples above use 200 columns or more.

## When it does not help

Small inputs, and models with many rows but only a few columns, are
passed to base R and run at base R’s speed. The QR and model fits also
need an optimized BLAS: with R’s reference BLAS (the default on Windows
and in CRAN’s macOS build) they are left to base R, while the other
functions keep their speedups. See [OpenBLAS and
OpenMP](https://ian-flores.github.io/blockqr/articles/blas-openmp.md)
for how to check yours.

Every timing, with other sizes, larger problems and comparisons with
other packages, is in
[`inst/bench/`](https://github.com/ian-flores/blockqr/tree/main/inst/bench)
along with the scripts that produced it.

## On this page
