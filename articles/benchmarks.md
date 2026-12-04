# Benchmarks

Speedup is the time for base R divided by the time for `blockqr` on the
same machine, so above 1 means `blockqr` is faster. Each value is the
median of at least three runs; run to run, timings vary by a few
percent. In every chart a hollow point is one thread and a filled point
is all cores, unless the legend says otherwise.

## At a glance

Three machines, all with OpenBLAS: an Apple Silicon Mac (R 4.5.2), and
two 16-core Linux servers on GCP (R 4.6.2), one ARM (Google Axion) and
one x86 (Intel Xeon).

![Dot plot of blockqr's speedup over base R for ten common tasks on
three machines (Mac, ARM and x86 Linux servers), on a log scale, with a
hollow point for one thread joined to a filled point for all cores. Only
whole-model fits on the Linux servers with all cores are near the 1x
line: glm() is just below it (0.95x-0.97x) and lm() just above
(1.15x-1.25x). Every other point is faster than base R. The largest
gains are cor() on the ARM server (157x on one thread; pairwise 997x
with all cores) and binary dist() (229x-478x with all
cores).](benchmarks_files/figure-html/glance-plot-1.png)

Table: speedup over base R, one thread / all cores

| case                           |         Mac | ARM (Axion) |  x86 (Xeon) |
|:-------------------------------|------------:|------------:|------------:|
| qr(), 100,000 x 1,000          |  3.2x / 17x | 4.3x / 4.5x | 5.9x / 4.2x |
| lm(), 100,000 x 200            | 1.8x / 5.0x | 1.7x / 1.2x | 1.7x / 1.2x |
| glm() logistic, 100,000 x 200  | 1.7x / 4.7x | 1.9x / 1.0x | 1.5x / 1.0x |
| cor(), 10,000 x 500            |   19x / 30x | 157x / 186x |   17x / 23x |
| cor(pairwise), 20,000 x 500    |  5.3x / 15x | 193x / 997x |   12x / 33x |
| dist(), 3,000 x 500            |   25x / 72x |   14x / 66x |   33x / 44x |
| dist(binary), 3,000 x 100      | 140x / 478x | 136x / 229x |  42x / 325x |
| scale(), 20,000 x 500          | 8.2x / 7.2x | 1.8x / 1.8x | 4.3x / 4.2x |
| acf(), n = 100,000, 1,000 lags |   29x / 23x | 7.9x / 7.7x | 8.1x / 8.1x |
| filter(), n = 1e6, 101 terms   |  8.3x / 12x |  4.0x / 19x |  3.2x / 12x |

- **Base R is very slow on ARM Linux for
  [`cor()`](https://rdrr.io/r/stats/cor.html) and
  [`cov()`](https://rdrr.io/r/stats/cor.html).** Base R accumulates
  these sums in `long double`, which on Linux for ARM64 is a 128-bit
  type computed in software. `blockqr` uses compensated double-precision
  sums instead, which are as accurate and run at full speed, so its
  advantage there is largest.
- **With many threads, base R’s [`qr()`](https://rdrr.io/r/base/qr.html)
  speeds up on the Linux servers** (it gets slower on the Mac), so the
  “all cores” gain for models is smaller there, and very tall,
  moderately wide fits (100,000 x 200) are roughly even. From 500
  columns, or 10,000 rows, `blockqr` stays well ahead.
- **The Mac’s “all cores” figures for
  [`dist()`](https://rdrr.io/r/stats/dist.html) and
  [`filter()`](https://rdrr.io/r/stats/filter.html)** come from a build
  with OpenMP (gcc, 8 threads). The default macOS toolchain builds
  without it, so there those functions run on one thread.

The rest of this page is from the Mac, except where a chart says
otherwise.

## QR decomposition and model fits

![Two line charts of blockqr's speedup over base R's qr() against the
number of columns p, on log scales, one line per row count n. With one
thread, speedup rises from about 0.6x at p = 10 to 3-4x at p = 1000.
With all cores, n = 100,000 rises from 1.2x to 17x, while n = 1,000 dips
below 1x at p = 200 before reaching 4.4x at p =
1000.](benchmarks_files/figure-html/speedup-plot-1.png)

- **With one thread** the gain comes from blocking alone. `blockqr` is
  2-4x faster from about 200 columns up (nb = 32 throughout), roughly
  even around 50, and slower (about 0.6x) at 10 columns.
- **With all cores** and many rows the gain grows to 8-17x. Part of that
  is base R getting *slower*: its column-at-a-time code makes many tiny
  BLAS calls, and multithreaded OpenBLAS roughly doubles base
  [`qr()`](https://rdrr.io/r/base/qr.html)’s time at n = 100,000.
  Compared with base R’s best setting (one thread), `blockqr` on all
  cores is 3.4-7.9x faster at n = 100,000 and p \>= 200.
- **Small problems lose**, especially with threads (n = 1,000, p = 200).
  That is why `path = "auto"` sends a problem to base R unless `p >= 64`
  and `n * p^2 >= 2e8`. Every case in this grid that the rule sends to
  `blockqr` is faster with both thread settings, for both the QR and the
  least-squares kernel that
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) and
  [`glm()`](https://rdrr.io/r/stats/glm.html) use. The chart forces the
  blocked path everywhere, to show where the cutoff comes from.

Whole model fits, n = 100,000 rows and p = 200 columns:

![Horizontal bar chart of the time for whole model fits, 100,000 rows by
200 columns, base R against blockqr. lm() takes 1.40 s and blm() 0.78 s
on one thread (1.8x); with all cores lm() slows to 2.90 s while blm()
takes 0.58 s (5.0x). glm() logistic takes 5.55 s and bqr_glm.fit 3.19 s
on one thread (1.7x), and 10.70 s against 2.29 s with all cores
(4.7x).](benchmarks_files/figure-html/models-plot-1.png)

The whole-model gain is smaller than the QR gain, because building the
model frame and model matrix (and the IRLS bookkeeping in
[`glm()`](https://rdrr.io/r/stats/glm.html)) is not sped up.

Table

| threads   |   lm() |  blm() | speedup | glm() logistic | bqr_glm.fit | speedup |
|:----------|-------:|-------:|--------:|---------------:|------------:|--------:|
| 1 thread  | 1.40 s | 0.78 s |    1.8x |         5.55 s |      3.19 s |    1.7x |
| all cores | 2.90 s | 0.58 s |    5.0x |        10.70 s |      2.29 s |    4.7x |

## Correlation and covariance

[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) /
[`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
against [`cor()`](https://rdrr.io/r/stats/cor.html) /
[`cov()`](https://rdrr.io/r/stats/cor.html), with the fast kernel forced
(`path = "blocked"`). Largest absolute difference from base R in any
cell: 1e-14.

![Two line charts of bcor()'s speedup over cor() against the number of
columns p, on log scales, one line per row count n. Speedup rises from
about 1.1-1.3x at 5 columns to about 4x at 25, 10x at 100 and 18-21x at
500 columns with one thread, reaching 25-30x at 500 columns with all
cores.](benchmarks_files/figure-html/cor-plot-1.png)

Speedup grows with the number of columns, because base R’s cost per pair
of columns is a full pass over the data while the BLAS product reuses
each column from cache. (The n = 100,000 line stops at 100 columns;
larger sizes were not run.) Other cases:

![Dot plot of the speedup of bcor() and bcov() over base R for other
cases, one thread (hollow) and all cores (filled), log scale. cov(),
cor(x, y) and complete.obs are 16x-19x on one thread; pairwise-complete
Pearson is about 5.0x; Spearman without missing values 2.9x (ranking is
not sped up), pairwise Spearman 14x; Kendall is 30x to 183x because it
uses an n log n
algorithm.](benchmarks_files/figure-html/cor-other-plot-1.png)

`cor(x, y)` has 200 columns in `y`. Kendall and pairwise Spearman were
run on one thread only. Pairwise-complete data have 2% of values missing
at random. Spearman is limited by ranking the data, which is not sped
up.

Table

| case                            | size         |  base R | 1 thread | all cores |
|:--------------------------------|:-------------|--------:|---------:|----------:|
| cov, everything                 | 20,000 x 500 |  3.37 s |    19.3x |     34.5x |
| cor(x, y), everything           | 20,000 x 500 |  2.67 s |    15.5x |     31.2x |
| cor, complete.obs               | 20,000 x 500 |  3.14 s |    18.9x |     32.6x |
| cor, pairwise.complete.obs      | 5,000 x 300  |  0.53 s |     5.0x |     12.5x |
| cor, pairwise.complete.obs      | 20,000 x 500 |  6.28 s |     5.3x |     14.5x |
| spearman, everything            | 20,000 x 200 |  0.97 s |     2.9x |      2.2x |
| spearman, pairwise.complete.obs | 5,000 x 100  |  4.66 s |    14.3x |       NAx |
| kendall, everything             | 1,000 x 20   |  0.63 s |    30.2x |       NAx |
| kendall, everything             | 10,000 x 10  | 16.82 s |   182.9x |       NAx |

## Distances

[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
against [`dist()`](https://rdrr.io/r/stats/dist.html). “direct” is the
cache-tiled kernel used for every method; “Gram” is the BLAS path used
for euclidean distances on finite data.
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
picks between them by the number of columns and threads. The 8-thread
runs are from a build with OpenMP (gcc).

![Two charts of bdist()'s speedup over dist(), log scales. Left:
euclidean distances on 3,000 rows against the number of columns (2 to
500). On one thread the Gram (BLAS) path rises from 1.9x to 25x and the
direct kernel from 1.0x to 5.2x; with 8 threads the direct kernel
reaches 37x and the Gram path 72x at 500 columns. Right: other methods
on 3,000 rows with 4 and 100 columns, direct kernel; one thread gives
0.9x to 7.0x, 8 threads 5.8x to
43x.](benchmarks_files/figure-html/dist-plot-1.png)

On the left, the timings at 2-8 columns are a few milliseconds and
noisy. With one thread the Gram path wins from 2 columns; with 8 threads
the threaded direct kernel is as fast or faster up to about 100 columns,
which is why
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
switches path by thread count. Binary distances are left out here and
shown separately below, because they use a different algorithm. Largest
relative difference from [`dist()`](https://rdrr.io/r/stats/dist.html):
2e-15.

Table

| method    | size        |  base R | 1 thr direct | 1 thr Gram | 8 thr direct | 8 thr Gram |
|:----------|:------------|--------:|-------------:|-----------:|-------------:|-----------:|
| euclidean | 1,000 x 2   | 0.001 s |         1.0x |       1.0x |         2.0x |       2.0x |
| euclidean | 1,000 x 4   | 0.002 s |         2.0x |       2.0x |         Infx |       2.0x |
| euclidean | 1,000 x 8   | 0.004 s |         4.0x |       4.0x |         4.0x |       4.0x |
| euclidean | 1,000 x 16  | 0.008 s |         2.7x |       8.0x |        10.0x |       3.3x |
| euclidean | 1,000 x 32  | 0.016 s |         3.2x |      16.0x |        16.0x |      16.0x |
| euclidean | 1,000 x 100 | 0.053 s |         3.8x |      13.2x |        26.5x |      26.5x |
| euclidean | 1,000 x 500 | 0.308 s |         4.7x |      17.1x |        23.6x |      43.9x |
| euclidean | 3,000 x 2   | 0.013 s |         1.0x |       1.9x |         4.7x |       2.3x |
| euclidean | 3,000 x 4   | 0.020 s |         1.7x |       2.9x |         6.7x |       3.3x |
| euclidean | 3,000 x 8   | 0.039 s |         3.0x |       4.9x |        12.7x |       5.4x |
| euclidean | 3,000 x 16  | 0.071 s |         2.6x |       7.9x |        15.2x |       6.3x |
| euclidean | 3,000 x 32  | 0.142 s |         3.0x |      10.9x |        29.2x |      16.2x |
| euclidean | 3,000 x 100 | 0.479 s |         4.0x |      17.1x |        36.8x |      39.9x |
| euclidean | 3,000 x 500 | 2.987 s |         5.2x |      24.9x |        32.7x |      71.7x |
| euclidean | 10,000 x 3  | 0.218 s |         1.3x |       2.6x |         4.4x |       2.8x |
| euclidean | 10,000 x 50 | 2.482 s |         3.3x |      13.7x |        40.0x |      20.7x |
| binary    | 3,000 x 4   | 0.083 s |         2.6x |         \- |        13.8x |         \- |
| binary    | 3,000 x 100 | 2.548 s |         0.9x |         \- |         7.2x |         \- |
| canberra  | 3,000 x 4   | 0.035 s |         0.9x |         \- |         6.8x |         \- |
| canberra  | 3,000 x 100 | 0.905 s |         1.0x |         \- |         7.8x |         \- |
| manhattan | 3,000 x 4   | 0.019 s |         2.1x |         \- |         9.5x |         \- |
| manhattan | 3,000 x 100 | 0.435 s |         2.9x |         \- |        42.8x |         \- |
| maximum   | 3,000 x 4   | 0.023 s |         2.3x |         \- |         7.3x |         \- |
| maximum   | 3,000 x 100 | 0.592 s |         7.0x |         \- |        24.3x |         \- |
| minkowski | 3,000 x 4   | 0.094 s |         1.2x |         \- |         5.8x |         \- |
| minkowski | 3,000 x 100 | 1.824 s |         1.1x |         \- |         6.9x |         \- |

The `binary` rows in this table are the direct kernel, not the bit-based
algorithm
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
uses for binary distances; see the next section.

## Scaling, time series and binary distances

![Four small charts of speedup over base R, log scales. Top left, acf()
on 100,000 points against the number of lags, one thread: bacf() is
slower than acf() at 8 lags (0.5x on the Mac) and crosses 1x between 16
and 32 lags on the Mac and between 64 and 128 lags on the Linux servers,
reaching 110x (Mac) at 5,000 lags. Top right, filter() on a million
points against filter length: 0.9x at 3 terms, 9.9x on one thread and
21x on 8 threads at 501 terms. Bottom left, scale(), one thread: 6.0x to
8.2x on the Mac. Bottom right, binary dist() on 3,000 rows against
columns: 41x to 329x on one thread and 130x to 960x on 8
threads.](benchmarks_files/figure-html/misc-plot-1.png)

- [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
  and binary
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  are bit-for-bit identical to base R.
- [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) is
  slower than [`acf()`](https://rdrr.io/r/stats/acf.html) below about 32
  lags on this machine (about 128 lags on the Linux servers), because
  the FFT has a fixed cost. With `path = "auto"` it hands anything under
  128 lags to [`acf()`](https://rdrr.io/r/stats/acf.html).
- [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
  with a 3-term filter is break-even, so `path = "auto"` keeps filters
  shorter than 8 terms in
  [`filter()`](https://rdrr.io/r/stats/filter.html).
- [`scale()`](https://rdrr.io/r/base/scale.html) and
  [`acf()`](https://rdrr.io/r/stats/acf.html) are not threaded, so only
  one-thread results are shown for them.

Table

| function | size | base R | 1 thread | 8 threads | difference from base R |
|:---|:---|---:|---:|---:|:---|
| scale() | 10000x50 | 0.0114 s | 7.0x | same | identical |
| scale() | 20000x500 | 0.2630 s | 8.2x | same | identical |
| scale() | 1e+06x5 | 0.0970 s | 6.0x | same | identical |
| acf() | n=1e5 lag=8 | 0.0031 s | 0.5x | same | 5e-15 |
| acf() | n=1e5 lag=16 | 0.0041 s | 0.7x | same | 5e-15 |
| acf() | n=1e5 lag=32 | 0.0071 s | 1.2x | same | 5e-15 |
| acf() | n=1e5 lag=64 | 0.0101 s | 1.5x | same | 5e-15 |
| acf() | n=1e5 lag=128 | 0.0188 s | 2.4x | same | 5e-15 |
| acf() | n=1e5 lag=1000 | 0.1670 s | 28.7x | same | 5e-15 |
| acf() | n=1e5 lag=5000 | 0.6620 s | 110.3x | same | 5e-15 |
| acf() | 4 series n=2e4 lag=500 | 0.2010 s | 23.5x | same | 2e-16 |
| filter() | n=1e6 k=3 | 0.0060 s | 0.9x | 1.2x | 0e+00 |
| filter() | n=1e6 k=13 | 0.0200 s | 3.1x | 3.1x | 0e+00 |
| filter() | n=1e6 k=101 | 0.1450 s | 8.3x | 11.6x | 0e+00 |
| filter() | n=1e6 k=501 | 0.7120 s | 9.9x | 20.6x | 0e+00 |
| dist(method = “binary”) | 3000x20 | 0.4450 s | 41.4x | 130.1x | identical |
| dist(method = “binary”) | 3000x100 | 2.5620 s | 140.4x | 477.9x | identical |
| dist(method = “binary”) | 3000x1000 | 29.2520 s | 328.7x | 959.5x | identical |

## Larger problems

Both Linux servers also ran much larger cases, with a 25-minute limit,
all cores and `path = "blocked"`. Every result that base R finished
matched it.

![Two dot plots, ARM and x86 servers, of the time in seconds (log scale)
for 18 large problems, base R (gold) against blockqr (red). blockqr
finishes every case in under 83 seconds. Base R did not finish 4 cases
on ARM and 1 on x86 within 25 minutes, including binary dist() of 50,000
rows on x86; on ARM that case took base R 1464 s and blockqr 1.1 s. A
dist() of 70,000 rows took base R 55 s (ARM) and 64 s (x86) against 1.6
s and 2.7 s.](benchmarks_files/figure-html/scale-plot-1.png)

- A [`dist()`](https://rdrr.io/r/stats/dist.html) of 70,000 rows (2.4
  billion distances, a 20 GB result) took about a minute in base R and a
  few seconds in `blockqr`.
- A binary [`dist()`](https://rdrr.io/r/stats/dist.html) of 50,000 rows
  took base R 24 minutes on ARM; `blockqr` took about a second.
- Memory use is the same as base R, except pairwise-complete
  correlations and [`acf()`](https://rdrr.io/r/stats/acf.html), which
  use up to about twice as much, and a very wide correlation (5,000
  columns), which uses about 1.4 times as much.

## Other packages

Other packages also make these computations fast. On the x86 server,
each at its default threading as you would call it. Red bars are
`blockqr`; an outlined, unfilled bar is a package whose result differs
from base R’s (a different `NA` pattern or a different column dropped as
aliased).

![Horizontal bar chart of speed relative to base R (log scale, 1x = base
R) for other packages on the x86 server, grouped by task. cor(): blockqr
18x, coop::pcor 25x, Rfast::cora 11x. dist(): blockqr 44x, Rfast 4.3x,
parallelDist 3.5x. dist() with 5% missing values: blockqr 8.5x and
parallelDist 13x, but parallelDist's result differs from base R. lm.fit:
blockqr 0.95x, Rfast::lmfit 3.2x, speedglm 2.8x, RcppEigen 0.24x; on the
rank-deficient design Rfast::lmfit errors and RcppEigen drops a
different column.](benchmarks_files/figure-html/alt-plot-1.png)

- Some packages are faster than `blockqr` for some tasks. `coop::pcor()`
  is slightly faster for complete-data correlations. `Rfast::lmfit()`
  and `speedglm` solve the normal equations, which squares the condition
  number of the design. On the rank-deficient design `Rfast::lmfit()`
  stops with an error and RcppEigen’s pivoted QR drops a different
  column; `speedglm` happened to agree with base R here.
- `parallelDist` gives a different result with missing values: it does
  not skip and rescale them as
  [`dist()`](https://rdrr.io/r/stats/dist.html) does.
- `blockqr` is for when the result must be base R’s: the same `NA`
  handling, rank decisions, warnings and attributes.

Tables, with the largest difference from base R’s result (relative to
the largest value)

**cor(), 10,000 x 500**

| implementation | seconds | vs base R | difference from base R |
|:---------------|:--------|:----------|:-----------------------|
| base R         | 1.236   | 1.0x      | identical              |
| blockqr::bcor  | 0.068   | 18.2x     | 4e-17                  |
| Rfast::cora    | 0.117   | 10.6x     | 1e-14                  |
| coop::pcor     | 0.049   | 25.2x     | 3e-17                  |

**dist(), 3,000 x 500**

| implementation        | seconds | vs base R | difference from base R |
|:----------------------|:--------|:----------|:-----------------------|
| base R                | 3.571   | 1.0x      | identical              |
| blockqr::bdist        | 0.081   | 44.1x     | 1e-15                  |
| parallelDist::parDist | 1.030   | 3.5x      | 2e-15                  |
| Rfast::Dist           | 0.840   | 4.3x      | 2e-15                  |

**dist(), 3,000 x 100, 5% NA**

| implementation        | seconds | vs base R | difference from base R |
|:----------------------|:--------|:----------|:-----------------------|
| base R                | 0.989   | 1.0x      | identical              |
| blockqr::bdist        | 0.116   | 8.5x      | identical              |
| parallelDist::parDist | 0.077   | 12.8x     | differs                |

**lm.fit, 100,000 x 200**

| implementation            | seconds | vs base R | difference from base R |
|:--------------------------|:--------|:----------|:-----------------------|
| base R                    | 0.449   | 1.0x      | identical              |
| blockqr::bqr_lm.fit       | 0.475   | 0.9x      | 3e-15                  |
| RcppEigen::fastLmPure(QR) | 1.847   | 0.2x      | 6e-15                  |
| Rfast::lmfit              | 0.141   | 3.2x      | 3e-15                  |
| speedglm::speedlm.fit     | 0.158   | 2.8x      | 3e-15                  |

**lm.fit, 100,000 x 201, rank-deficient**

| implementation            | seconds | vs base R | difference from base R |
|:--------------------------|:--------|:----------|:-----------------------|
| base R                    | 0.442   | 1.0x      | identical              |
| blockqr::bqr_lm.fit       | 0.495   | 0.9x      | 3e-15                  |
| RcppEigen::fastLmPure(QR) | 1.948   | 0.2x      | differs                |
| Rfast::lmfit              |         |           | error                  |
| speedglm::speedlm.fit     | 0.168   | 2.6x      | 3e-15                  |

## Raw data

All timings, including the cases not shown here, are in
[`inst/bench/`](https://github.com/ian-flores/blockqr/tree/main/inst/bench)
with the scripts that produced them.
