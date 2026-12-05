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
  moderately wide fits (100,000 x 200) are roughly even with the blocked
  code (the all-cores points for
  [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`glm()`](https://rdrr.io/r/stats/glm.html) in the chart were measured
  with it). So on Linux with a multithreaded BLAS, `path = "auto"` now
  leaves such fits (under 300 columns and more than 300 rows per column)
  to base R, and they run at base R’s speed:
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) is
  1.00x and `bqr_glm.fit` 1.01x there. From 300 columns, or 300 or fewer
  rows per column, `blockqr` stays ahead.
- **The Mac’s “all cores” figures for
  [`dist()`](https://rdrr.io/r/stats/dist.html) and
  [`filter()`](https://rdrr.io/r/stats/filter.html)** come from a build
  with OpenMP (gcc, 8 threads). The default macOS toolchain builds
  without it, so there those functions run on one thread.

Each section below has a tab per machine. The charts in the tabs use the
same scales, so switching tabs compares the machines directly.

## QR decomposition

Speedup of
[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md) over
base R’s [`qr()`](https://rdrr.io/r/base/qr.html) (LINPACK `dqrdc2`),
with the blocked path forced everywhere (`path = "blocked"`, block size
32), to show where the `path = "auto"` cutoff comes from.

- **With one thread** the gain comes from blocking alone, and the three
  machines agree: `blockqr` is faster from 200 columns (1.5x-2.8x) up to
  2.3x-5.9x at 1,000 columns, roughly even around 50 columns, and slower
  at 10 columns (0.3x-0.8x).
- **With all cores the machines differ.** On the Mac, base
  [`qr()`](https://rdrr.io/r/base/qr.html) gets *slower* with threads:
  its column-at-a-time code makes many tiny BLAS calls, and
  multithreaded OpenBLAS roughly doubles its time at n = 100,000. So the
  Mac’s all-cores gain at n = 100,000 grows to 8.1x-17x; against base
  R’s best setting there (one thread) it is 3.4x-7.9x. On the Linux
  servers base [`qr()`](https://rdrr.io/r/base/qr.html) speeds up with
  threads (at 100,000 x 1,000 from 36 s to 6.75 s on ARM), so the
  all-cores gain at n = 100,000 is smaller (1.6x-4.5x on ARM, 1.2x-4.2x
  on x86, from 200 columns). Their largest gains are at 10,000 rows and
  1,000 columns (21x on ARM, 10.0x on x86).
- **Small problems lose**, especially with threads: n = 1,000 with 200
  columns on the Mac, and 100,000 rows with 10-50 columns on the Linux
  servers. That is why `path = "auto"` sends a problem to base R unless
  `p >= 64` and `n * p^2 >= 2e8`. On all three machines, every case in
  this grid that the rule sends to `blockqr` is faster with both thread
  settings, for both the QR and the least-squares kernel that
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) and
  [`glm()`](https://rdrr.io/r/stats/glm.html) use.
- **Very tall matrices with BLAS threads on Linux.** On the Linux
  servers with all cores, base R’s least squares catches up with the
  blocked code when there are many rows per column and few columns: at
  100,000 x 100 the blocked fit is 0.62x and at 100,000 x 200
  0.90x-1.03x of base R’s speed. From 300 columns it wins at every
  height measured (1.18x-3.81x, up to 3,333 rows per column), and below
  300 columns it wins up to 300 rows per column (1.02x-1.29x on x86). So
  where the BLAS runs more than one thread on Linux, `path = "auto"`
  also requires `p >= 300` or `n / p <= 300`
  ([`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)’s
  `tall_p_min` and `tall_max`); every case in these grids that the full
  rule sends to `blockqr` is faster, by at least 1.02x for least
  squares. With one thread, and on the Mac, the condition does not
  apply.

&nbsp;

- Mac
- ARM (Axion)
- x86 (Xeon)

![Two line charts, Mac, of blockqr's speedup over base R's qr() against
the number of columns p (10 to 1,000), log scales, one line per row
count n. With one thread, speedup goes from 0.6x-0.7x at p = 10 to
3.2x-4.1x at p = 1,000. With all cores, n = 100,000 goes from 1.2x at p
= 10 to 17x at p = 1,000; the largest all-cores speedup is 17x, at n =
100,000 and p = 1,000.](benchmarks_files/figure-html/qr-tabs-1.png)

Table

| size            | base R, 1 thread | 1 thread | base R, all cores | all cores |
|:----------------|-----------------:|---------:|------------------:|----------:|
| 1,000 x 10      |             0 ms |     0.6x |              0 ms |      0.6x |
| 1,000 x 50      |             1 ms |     0.9x |              1 ms |      0.8x |
| 1,000 x 200     |             9 ms |     1.8x |              8 ms |      0.6x |
| 1,000 x 500     |            48 ms |     2.7x |             46 ms |      1.7x |
| 1,000 x 1,000   |           0.16 s |     3.2x |            0.15 s |      4.4x |
| 10,000 x 10     |             1 ms |     0.7x |              1 ms |      0.6x |
| 10,000 x 50     |             8 ms |     1.0x |              8 ms |      1.0x |
| 10,000 x 200    |           0.11 s |     2.2x |            0.11 s |      1.7x |
| 10,000 x 500    |           0.73 s |     3.5x |            0.73 s |      2.4x |
| 10,000 x 1,000  |           3.00 s |     4.1x |            2.85 s |      3.3x |
| 100,000 x 10    |             6 ms |     0.6x |             11 ms |      1.2x |
| 100,000 x 50    |            89 ms |     1.1x |            0.18 s |      2.7x |
| 100,000 x 200   |           1.10 s |     2.1x |            2.64 s |      8.1x |
| 100,000 x 500   |           7.05 s |     3.5x |              15 s |       14x |
| 100,000 x 1,000 |             30 s |     3.2x |              64 s |       17x |

![Two line charts, ARM (Axion), of blockqr's speedup over base R's qr()
against the number of columns p (10 to 1,000), log scales, one line per
row count n. With one thread, speedup goes from 0.4x-0.7x at p = 10 to
2.3x-4.3x at p = 1,000. With all cores, n = 100,000 goes from 0.6x at p
= 10 to 4.5x at p = 1,000; the largest all-cores speedup is 21x, at n =
10,000 and p = 1,000.](benchmarks_files/figure-html/qr-tabs-2.png)

Table

| size            | base R, 1 thread | 1 thread | base R, all cores | all cores |
|:----------------|-----------------:|---------:|------------------:|----------:|
| 1,000 x 10      |             0 ms |     0.4x |              0 ms |      0.4x |
| 1,000 x 50      |             1 ms |     0.7x |              1 ms |      0.8x |
| 1,000 x 200     |             8 ms |     1.5x |              8 ms |      2.2x |
| 1,000 x 500     |            43 ms |     2.1x |             42 ms |      4.6x |
| 1,000 x 1,000   |           0.14 s |     2.3x |            0.15 s |      7.0x |
| 10,000 x 10     |             0 ms |     0.6x |              0 ms |      0.6x |
| 10,000 x 50     |             7 ms |     0.8x |              8 ms |      1.5x |
| 10,000 x 200    |           0.11 s |     1.9x |            0.10 s |      3.9x |
| 10,000 x 500    |           0.63 s |     2.7x |            0.66 s |      9.2x |
| 10,000 x 1,000  |           3.00 s |     3.8x |            3.39 s |       21x |
| 100,000 x 10    |             6 ms |     0.7x |              4 ms |      0.6x |
| 100,000 x 50    |            90 ms |     1.0x |             37 ms |      0.7x |
| 100,000 x 200   |           1.40 s |     2.4x |            0.35 s |      1.6x |
| 100,000 x 500   |           9.03 s |     3.7x |            1.94 s |      3.1x |
| 100,000 x 1,000 |             36 s |     4.3x |            6.75 s |      4.5x |

![Two line charts, x86 (Xeon), of blockqr's speedup over base R's qr()
against the number of columns p (10 to 1,000), log scales, one line per
row count n. With one thread, speedup goes from 0.3x-0.8x at p = 10 to
3.2x-5.9x at p = 1,000. With all cores, n = 100,000 goes from 0.8x at p
= 10 to 4.2x at p = 1,000; the largest all-cores speedup is 10.0x, at n
= 10,000 and p = 1,000.](benchmarks_files/figure-html/qr-tabs-3.png)

Table

| size            | base R, 1 thread | 1 thread | base R, all cores | all cores |
|:----------------|-----------------:|---------:|------------------:|----------:|
| 1,000 x 10      |             0 ms |     0.3x |              0 ms |      0.4x |
| 1,000 x 50      |             0 ms |     0.7x |              1 ms |      0.6x |
| 1,000 x 200     |             6 ms |     1.5x |              6 ms |      1.1x |
| 1,000 x 500     |            39 ms |     2.7x |             35 ms |      2.9x |
| 1,000 x 1,000   |           0.13 s |     3.2x |            0.12 s |      3.9x |
| 10,000 x 10     |             0 ms |     0.5x |              0 ms |      0.5x |
| 10,000 x 50     |             8 ms |     1.1x |              7 ms |      1.1x |
| 10,000 x 200    |           0.11 s |     2.8x |            0.11 s |      3.2x |
| 10,000 x 500    |           0.67 s |     3.7x |            0.67 s |      5.5x |
| 10,000 x 1,000  |           2.55 s |     4.9x |            2.53 s |     10.0x |
| 100,000 x 10    |             8 ms |     0.8x |              8 ms |      0.8x |
| 100,000 x 50    |           0.13 s |     1.0x |             81 ms |      0.8x |
| 100,000 x 200   |           1.35 s |     2.0x |            0.48 s |      1.2x |
| 100,000 x 500   |           9.44 s |     4.0x |            2.53 s |      2.4x |
| 100,000 x 1,000 |             42 s |     5.9x |              10 s |      4.2x |

## Model fits

Whole model fits, n = 100,000 rows and p = 200 columns:
[`lm()`](https://rdrr.io/r/stats/lm.html) against
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md), and
logistic [`glm()`](https://rdrr.io/r/stats/glm.html) against
`bqr_glm.fit`. The gain is smaller than the QR gain, because building
the model frame and model matrix (and the IRLS bookkeeping in
[`glm()`](https://rdrr.io/r/stats/glm.html)) is not sped up.

- **With one thread**,
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) is
  1.7x-1.8x faster than [`lm()`](https://rdrr.io/r/stats/lm.html) and
  `bqr_glm.fit` 1.5x-1.9x faster than
  [`glm()`](https://rdrr.io/r/stats/glm.html) on all three machines.
- **With all cores on the Mac**, base R gets slower
  ([`lm()`](https://rdrr.io/r/stats/lm.html) goes from 1.4 s to 2.9 s),
  so `blockqr` is 5.0x ([`lm()`](https://rdrr.io/r/stats/lm.html)) and
  4.7x ([`glm()`](https://rdrr.io/r/stats/glm.html)) faster.
- **With all cores on the Linux servers**, base R speeds up, and these
  tall, moderately wide fits were roughly even with the blocked code
  (shown in the chart):
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) was
  1.15x-1.25x and `bqr_glm.fit` 0.95x-0.97x. With a multithreaded BLAS
  on Linux, `path = "auto"` now gives such fits (100,000 rows per 200
  columns is 500 rows per column) to base R’s code, so they take base
  R’s time (1.00x for
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md),
  1.01x for `bqr_glm.fit` in a later run). With more columns, or fewer
  rows, `blockqr` pulls ahead again (see the QR section above).

&nbsp;

- Mac
- ARM (Axion)
- x86 (Xeon)

![Horizontal bar chart, Mac, of the time for whole model fits, 100,000
rows by 200 columns, base R against blockqr. lm() takes 1.40 s and blm()
0.78 s on one thread (1.81x); with all cores 2.90 s against 0.58 s
(5.01x). glm() logistic takes 5.55 s and bqr_glm.fit 3.19 s on one
thread (1.74x), and 10.70 s against 2.29 s with all cores
(4.67x).](benchmarks_files/figure-html/models-tabs-1.png)

Table

| threads   |   lm() |  blm() | speedup | glm() logistic | bqr_glm.fit | speedup |
|:----------|-------:|-------:|--------:|---------------:|------------:|--------:|
| 1 thread  | 1.40 s | 0.78 s |   1.81x |         5.55 s |      3.19 s |   1.74x |
| all cores | 2.90 s | 0.58 s |   5.01x |        10.70 s |      2.29 s |   4.67x |

![Horizontal bar chart, ARM (Axion), of the time for whole model fits,
100,000 rows by 200 columns, base R against blockqr. lm() takes 1.60 s
and blm() 0.96 s on one thread (1.66x); with all cores 0.54 s against
0.43 s (1.25x). glm() logistic takes 7.01 s and bqr_glm.fit 3.62 s on
one thread (1.94x), and 1.99 s against 2.05 s with all cores
(0.97x).](benchmarks_files/figure-html/models-tabs-2.png)

Table

| threads   |   lm() |  blm() | speedup | glm() logistic | bqr_glm.fit | speedup |
|:----------|-------:|-------:|--------:|---------------:|------------:|--------:|
| 1 thread  | 1.60 s | 0.96 s |   1.66x |         7.01 s |      3.62 s |   1.94x |
| all cores | 0.54 s | 0.43 s |   1.25x |         1.99 s |      2.05 s |   0.97x |

![Horizontal bar chart, x86 (Xeon), of the time for whole model fits,
100,000 rows by 200 columns, base R against blockqr. lm() takes 1.62 s
and blm() 0.94 s on one thread (1.73x); with all cores 0.75 s against
0.65 s (1.15x). glm() logistic takes 6.32 s and bqr_glm.fit 4.08 s on
one thread (1.55x), and 2.88 s against 3.02 s with all cores
(0.95x).](benchmarks_files/figure-html/models-tabs-3.png)

Table

| threads   |   lm() |  blm() | speedup | glm() logistic | bqr_glm.fit | speedup |
|:----------|-------:|-------:|--------:|---------------:|------------:|--------:|
| 1 thread  | 1.62 s | 0.94 s |   1.73x |         6.32 s |      4.08 s |   1.55x |
| all cores | 0.75 s | 0.65 s |   1.15x |         2.88 s |      3.02 s |   0.95x |

## Reference BLAS

The QR and model fits do most of their work in level-3 BLAS calls, so
they need an optimized BLAS. R’s reference BLAS (the default on Windows
and in CRAN’s macOS build, and Debian/Ubuntu’s `libblas3`) runs those
calls as plain loops. This comparison ran on one core of a Debian
container (ARM64, Apple M-series host), with the blocked path forced
(`path = "blocked"`) and only the BLAS switched: OpenBLAS with one
thread, or the netlib reference BLAS.

- **With OpenBLAS** the blocked code is 0.9x-3.9x the speed of base R
  for the QR and 0.8x-3.7x for least squares, the low ends at 64
  columns.
- **With the reference BLAS** it is slower at every size: 0.63x-0.87x
  for the QR and 0.43x-0.83x for least squares. Blocking buys nothing
  when the matrix products are plain loops, and forming the block
  reflectors is extra work.

So when the loaded BLAS looks like the reference one, `path = "auto"`
leaves [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md),
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md),
[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
and the other QR functions to base R, and they run at base R’s speed
(see
[`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)
and its `fast_blas` argument). The other functions do not need an
optimized BLAS and keep their speedups with the reference one (in the
same container,
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) was
38-47x and
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
3-19x faster than base R).

![Dot plot of the speedup of blockqr's blocked QR and least squares over
base R for 16 matrix sizes from 5,000 x 64 to 100,000 x 200, on one
core, log scale. With OpenBLAS (filled points) the speedup is 0.9x-3.9x
for the QR and 0.8x-3.7x for least squares; with the reference BLAS
(hollow points) it is 0.63x-0.87x and 0.43x-0.83x, below 1 at every
size.](benchmarks_files/figure-html/refblas-plot-1.png)

Table

| size | QR, OpenBLAS | QR, reference | least squares, OpenBLAS | least squares, reference |
|:---|---:|---:|---:|---:|
| 5,000 x 64 | 1.00x | 0.63x | 0.91x | 0.43x |
| 5,000 x 100 | 1.41x | 0.69x | 1.10x | 0.51x |
| 5,000 x 150 | 1.94x | 0.76x | 1.66x | 0.62x |
| 5,000 x 200 | 2.24x | 0.77x | 2.06x | 0.65x |
| 5,000 x 300 | 2.87x | 0.78x | 2.66x | 0.72x |
| 5,000 x 500 | 3.86x | 0.87x | 3.67x | 0.73x |
| 20,000 x 64 | 0.93x | 0.67x | 0.84x | 0.45x |
| 20,000 x 100 | 1.38x | 0.73x | 1.20x | 0.51x |
| 20,000 x 150 | 1.85x | 0.83x | 1.68x | 0.60x |
| 20,000 x 200 | 2.30x | 0.83x | 2.03x | 0.69x |
| 20,000 x 300 | 2.89x | 0.86x | 2.62x | 0.76x |
| 20,000 x 500 | 3.85x | 0.86x | 3.48x | 0.83x |
| 100,000 x 64 | 0.92x | 0.68x | 0.83x | 0.44x |
| 100,000 x 100 | 1.29x | 0.73x | 1.13x | 0.56x |
| 100,000 x 150 | 1.91x | 0.73x | 1.69x | 0.58x |
| 100,000 x 200 | 2.24x | 0.79x | 1.99x | 0.69x |

## Correlation and covariance

[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) /
[`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
against [`cor()`](https://rdrr.io/r/stats/cor.html) /
[`cov()`](https://rdrr.io/r/stats/cor.html), with the fast kernel forced
(`path = "blocked"`). Largest absolute difference from base R in any
cell, on any machine: 1e-14.

- **Speedup grows with the number of columns**, because base R’s cost
  per pair of columns is a full pass over the data while the BLAS
  product reuses each column from cache. With 500 columns and one thread
  it is 16x-19x on the Mac and 12x-17x on x86; with all cores 25x-30x
  and 14x-23x. With 5 columns those two are slightly slower than base R.
- **On ARM base R is much slower** (see “At a glance”: its `long double`
  sums run in software). [`cor()`](https://rdrr.io/r/stats/cor.html) of
  10,000 x 500 takes base R 70 s there, against 1.64 s on the Mac and
  1.22 s on x86, so
  [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) is
  2.7x-2.8x faster even at 5 columns and 148x-186x at 500.
- The n = 100,000 line stops at 100 columns on every machine; larger
  sizes were not run here (see “Larger problems” below).
- In the second chart, `cor(x, y)` has 200 columns in `y`, and
  pairwise-complete data have 2% of values missing at random. Spearman
  is limited by ranking the data, which is not sped up. Kendall and
  pairwise Spearman were run on one thread, and on the Mac only.

&nbsp;

- Mac
- ARM (Axion)
- x86 (Xeon)

![Two line charts, Mac, of bcor()'s speedup over cor() against the
number of columns p (5 to 500), log scales, one line per row count n.
With one thread, speedup goes from 0.8x-0.9x at 5 columns to 5.5x-7.8x
at 100 and 16x-19x at 500 columns; with all cores it reaches 25x-30x at
500 columns.](benchmarks_files/figure-html/cor-tabs-1.png)

Other cases:

![Dot plot, Mac, of the speedup of bcor() and bcov() over base R for
other cases, one thread (hollow) and all cores (filled), log scale.
cov(), cor(x, y) and complete.obs are 16x-19x on one thread;
pairwise-complete Pearson 5.0x-5.3x on one thread and 12x-15x with all
cores; Spearman without missing values 2.9x. Kendall is 30x-183x because
it uses an n log n
algorithm.](benchmarks_files/figure-html/cor-tabs-2.png)

Table

| case                            | size         | base R | 1 thread | all cores |
|:--------------------------------|:-------------|-------:|---------:|----------:|
| cov, everything                 | 20,000 x 500 | 3.37 s |      19x |       35x |
| cor(x, y), everything           | 20,000 x 500 | 2.67 s |      16x |       31x |
| cor, complete.obs               | 20,000 x 500 | 3.14 s |      19x |       33x |
| cor, pairwise.complete.obs      | 5,000 x 300  | 0.53 s |     5.0x |       12x |
| cor, pairwise.complete.obs      | 20,000 x 500 | 6.28 s |     5.3x |       15x |
| spearman, everything            | 20,000 x 200 | 0.97 s |     2.9x |      2.2x |
| spearman, pairwise.complete.obs | 5,000 x 100  | 4.66 s |      14x |           |
| kendall, everything             | 1,000 x 20   | 0.63 s |      30x |           |
| kendall, everything             | 10,000 x 10  |   17 s |     183x |           |

![Two line charts, ARM (Axion), of bcor()'s speedup over cor() against
the number of columns p (5 to 500), log scales, one line per row count
n. With one thread, speedup goes from 2.7x-2.8x at 5 columns to 36x-38x
at 100 and 148x-157x at 500 columns; with all cores it reaches 171x-186x
at 500 columns.](benchmarks_files/figure-html/cor-tabs-3.png)

Other cases:

![Dot plot, ARM (Axion), of the speedup of bcor() and bcov() over base R
for other cases, one thread (hollow) and all cores (filled), log scale.
cov(), cor(x, y) and complete.obs are 98x-156x on one thread;
pairwise-complete Pearson 180x-193x on one thread and 672x-997x with all
cores; Spearman without missing values 33x. 3 cases (Kendall and
pairwise Spearman) were not run on this
machine.](benchmarks_files/figure-html/cor-tabs-4.png)

Table

| case                            | size         |  base R | 1 thread | all cores |
|:--------------------------------|:-------------|--------:|---------:|----------:|
| cov, everything                 | 20,000 x 500 |   138 s |     156x |      188x |
| cor(x, y), everything           | 20,000 x 500 |   111 s |      98x |      109x |
| cor, complete.obs               | 20,000 x 500 |   132 s |     156x |      186x |
| cor, pairwise.complete.obs      | 5,000 x 300  |    30 s |     180x |      672x |
| cor, pairwise.complete.obs      | 20,000 x 500 |   330 s |     193x |      997x |
| spearman, everything            | 20,000 x 200 |    22 s |      33x |       34x |
| spearman, pairwise.complete.obs | 5,000 x 100  | not run |          |           |
| kendall, everything             | 1,000 x 20   | not run |          |           |
| kendall, everything             | 10,000 x 10  | not run |          |           |

![Two line charts, x86 (Xeon), of bcor()'s speedup over cor() against
the number of columns p (5 to 500), log scales, one line per row count
n. With one thread, speedup goes from 0.8x-0.9x at 5 columns to
5.3x-7.4x at 100 and 12x-17x at 500 columns; with all cores it reaches
14x-23x at 500 columns.](benchmarks_files/figure-html/cor-tabs-5.png)

Other cases:

![Dot plot, x86 (Xeon), of the speedup of bcor() and bcov() over base R
for other cases, one thread (hollow) and all cores (filled), log scale.
cov(), cor(x, y) and complete.obs are 13x-17x on one thread;
pairwise-complete Pearson 11x-12x on one thread and 23x-33x with all
cores; Spearman without missing values 1.5x. 3 cases (Kendall and
pairwise Spearman) were not run on this
machine.](benchmarks_files/figure-html/cor-tabs-6.png)

Table

| case                            | size         |  base R | 1 thread | all cores |
|:--------------------------------|:-------------|--------:|---------:|----------:|
| cov, everything                 | 20,000 x 500 |  2.39 s |      17x |       21x |
| cor(x, y), everything           | 20,000 x 500 |  1.98 s |      13x |       16x |
| cor, complete.obs               | 20,000 x 500 |  2.40 s |      17x |       20x |
| cor, pairwise.complete.obs      | 5,000 x 300  |  0.89 s |      11x |       23x |
| cor, pairwise.complete.obs      | 20,000 x 500 |  9.91 s |      12x |       33x |
| spearman, everything            | 20,000 x 200 |  1.05 s |     1.5x |      1.5x |
| spearman, pairwise.complete.obs | 5,000 x 100  | not run |          |           |
| kendall, everything             | 1,000 x 20   | not run |          |           |
| kendall, everything             | 10,000 x 10  | not run |          |           |

## Distances

[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
against [`dist()`](https://rdrr.io/r/stats/dist.html). “direct” is the
cache-tiled kernel used for every method; “Gram” is the BLAS path used
for euclidean distances on finite data.
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
picks between them by the number of columns and threads. Binary
distances use a different algorithm and are in the next section. Largest
relative difference from [`dist()`](https://rdrr.io/r/stats/dist.html)
on any machine: 2e-15.

- **With one thread** the Gram path is as fast as the direct kernel or
  faster at almost every size on all three machines, reaching 14x-33x at
  3,000 x 500. Timings at 2-8 columns are a few milliseconds and noisy.
- **With threads the best path depends on the machine.** On the Mac (8
  threads, a build with OpenMP via gcc; the default macOS toolchain has
  no OpenMP) the threaded direct kernel is as fast or faster up to about
  100 columns. On ARM (16 threads) the Gram path is faster at 3,000 rows
  up to 100 columns and the direct kernel at 500; but a larger grid
  (5,000 to 20,000 rows by 4 to 500 columns) shows that from 10,000 rows
  the direct kernel wins below 200-300 columns and the Gram path from
  300, so ARM Linux uses the Gram path from 300 columns. On x86 (16
  threads) the Gram path is *slower than base R* at 3,000 rows with 4 to
  16 columns, because the BLAS’s threads and
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)’s
  compete, and slower than the direct kernel at every size of the larger
  grid (1.4x-28x the direct kernel’s time, up to 500 columns), so there
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  uses the direct kernel below 1,000 columns.
- **Other methods** (direct kernel) gain little on one thread, and
  canberra and minkowski are about even with base R. With threads they
  are 6.7x-43x faster at 100 columns.

&nbsp;

- Mac
- ARM (Axion)
- x86 (Xeon)

![Two charts, Mac, of bdist()'s speedup over dist(), log scales. Left:
euclidean distances on 3,000 rows against the number of columns (2 to
500). On one thread the Gram (BLAS) path goes from 1.9x to 25x and the
direct kernel from 1.0x to 5.2x; with 8 threads the direct kernel goes
from 4.7x to 33x and the Gram path from 2.3x to 72x (lowest 2.3x).
Right: other methods on 3,000 rows with 4 and 100 columns, direct
kernel; one thread gives 0.9x-7.0x, 8 threads gives
5.8x-43x.](benchmarks_files/figure-html/dist-tabs-1.png)

Table

| method    | size        |  base R | 1 thr direct | 1 thr Gram | 8 thr direct | 8 thr Gram |
|:----------|:------------|--------:|-------------:|-----------:|-------------:|-----------:|
| euclidean | 1,000 x 2   | 0.001 s |         1.0x |       1.0x |         2.0x |       2.0x |
| euclidean | 1,000 x 4   | 0.002 s |         2.0x |       2.0x |           \- |       2.0x |
| euclidean | 1,000 x 8   | 0.004 s |         4.0x |       4.0x |         4.0x |       4.0x |
| euclidean | 1,000 x 16  | 0.008 s |         2.7x |       8.0x |        10.0x |       3.3x |
| euclidean | 1,000 x 32  | 0.016 s |         3.2x |        16x |          16x |        16x |
| euclidean | 1,000 x 100 | 0.053 s |         3.8x |        13x |          27x |        26x |
| euclidean | 1,000 x 500 | 0.308 s |         4.7x |        17x |          24x |        44x |
| euclidean | 3,000 x 2   | 0.013 s |         1.0x |       1.9x |         4.7x |       2.3x |
| euclidean | 3,000 x 4   | 0.020 s |         1.7x |       2.9x |         6.7x |       3.3x |
| euclidean | 3,000 x 8   | 0.039 s |         3.0x |       4.9x |          13x |       5.4x |
| euclidean | 3,000 x 16  | 0.071 s |         2.6x |       7.9x |          15x |       6.3x |
| euclidean | 3,000 x 32  | 0.142 s |         3.0x |        11x |          29x |        16x |
| euclidean | 3,000 x 100 | 0.479 s |         4.0x |        17x |          37x |        40x |
| euclidean | 3,000 x 500 | 2.987 s |         5.2x |        25x |          33x |        72x |
| euclidean | 10,000 x 3  | 0.218 s |         1.3x |       2.6x |         4.4x |       2.8x |
| euclidean | 10,000 x 50 | 2.482 s |         3.3x |        14x |          40x |        21x |
| binary    | 3,000 x 4   | 0.083 s |         2.6x |         \- |          14x |         \- |
| binary    | 3,000 x 100 | 2.548 s |         0.9x |         \- |         7.2x |         \- |
| canberra  | 3,000 x 4   | 0.035 s |         0.9x |         \- |         6.8x |         \- |
| canberra  | 3,000 x 100 | 0.905 s |         1.0x |         \- |         7.8x |         \- |
| manhattan | 3,000 x 4   | 0.019 s |         2.1x |         \- |         9.5x |         \- |
| manhattan | 3,000 x 100 | 0.435 s |         2.9x |         \- |          43x |         \- |
| maximum   | 3,000 x 4   | 0.023 s |         2.3x |         \- |         7.3x |         \- |
| maximum   | 3,000 x 100 | 0.592 s |         7.0x |         \- |          24x |         \- |
| minkowski | 3,000 x 4   | 0.094 s |         1.2x |         \- |         5.8x |         \- |
| minkowski | 3,000 x 100 | 1.824 s |         1.1x |         \- |         6.9x |         \- |

The `binary` rows in this table are the direct kernel, not the bit-based
algorithm
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
uses for binary distances; see the next section. A “-” is a time too
short to measure.

![Two charts, ARM (Axion), of bdist()'s speedup over dist(), log scales.
Left: euclidean distances on 3,000 rows against the number of columns (2
to 500). On one thread the Gram (BLAS) path goes from 1.2x to 14x and
the direct kernel from 1.1x to 6.7x; with 16 threads the direct kernel
goes from 0.9x to 66x and the Gram path from 2.7x to 49x (lowest 2.7x).
Right: other methods on 3,000 rows with 4 and 100 columns, direct
kernel; one thread gives 1.0x-5.6x, 16 threads gives
1.3x-19x.](benchmarks_files/figure-html/dist-tabs-2.png)

Table

| method | size | base R | 1 thr direct | 1 thr Gram | 16 thr direct | 16 thr Gram |
|:---|:---|---:|---:|---:|---:|---:|
| euclidean | 1,000 x 2 | 0.002 s | 1.0x | 2.0x | 2.0x | \- |
| euclidean | 1,000 x 4 | 0.003 s | 3.0x | 3.0x | 2.0x | 2.0x |
| euclidean | 1,000 x 8 | 0.004 s | 2.0x | 4.0x | \- | 5.0x |
| euclidean | 1,000 x 16 | 0.009 s | 4.5x | 4.5x | \- | 8.0x |
| euclidean | 1,000 x 32 | 0.017 s | 4.2x | 5.7x | \- | 17x |
| euclidean | 1,000 x 100 | 0.050 s | 4.5x | 7.1x | 25x | 17x |
| euclidean | 1,000 x 500 | 0.285 s | 5.7x | 8.1x | 37x | 23x |
| euclidean | 3,000 x 2 | 0.020 s | 1.1x | 1.2x | 0.9x | 2.7x |
| euclidean | 3,000 x 4 | 0.027 s | 1.5x | 1.6x | 1.3x | 4.5x |
| euclidean | 3,000 x 8 | 0.045 s | 2.2x | 2.5x | 2.1x | 6.4x |
| euclidean | 3,000 x 16 | 0.081 s | 3.0x | 3.9x | 3.9x | 8.2x |
| euclidean | 3,000 x 32 | 0.155 s | 3.8x | 5.7x | 7.0x | 17x |
| euclidean | 3,000 x 100 | 0.468 s | 4.5x | 9.0x | 20x | 33x |
| euclidean | 3,000 x 500 | 2.832 s | 6.7x | 14x | 66x | 49x |
| euclidean | 10,000 x 3 | 0.275 s | 1.1x | 1.3x | 2.6x | 2.0x |
| euclidean | 10,000 x 50 | 2.694 s | 4.0x | 7.4x | 24x | 24x |
| binary | 3,000 x 4 | 0.084 s | 5.3x | \- | 3.9x | \- |
| binary | 3,000 x 100 | 2.569 s | 103x | \- | 112x | \- |
| canberra | 3,000 x 4 | 0.038 s | 1.0x | \- | 1.9x | \- |
| canberra | 3,000 x 100 | 0.781 s | 1.0x | \- | 12x | \- |
| manhattan | 3,000 x 4 | 0.026 s | 1.5x | \- | 1.3x | \- |
| manhattan | 3,000 x 100 | 0.468 s | 5.6x | \- | 19x | \- |
| maximum | 3,000 x 4 | 0.067 s | 1.1x | \- | 3.2x | \- |
| maximum | 3,000 x 100 | 0.750 s | 1.3x | \- | 15x | \- |
| minkowski | 3,000 x 4 | 0.117 s | 1.0x | \- | 5.3x | \- |
| minkowski | 3,000 x 100 | 1.272 s | 1.0x | \- | 12x | \- |

The `binary` rows in this table are the direct kernel, not the bit-based
algorithm
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
uses for binary distances; see the next section. A “-” is a time too
short to measure.

![Two charts, x86 (Xeon), of bdist()'s speedup over dist(), log scales.
Left: euclidean distances on 3,000 rows against the number of columns (2
to 500). On one thread the Gram (BLAS) path goes from 1.4x to 33x and
the direct kernel from 1.1x to 7.4x; with 16 threads the direct kernel
goes from 1.6x to 44x and the Gram path from 3.5x to 20x (lowest 0.2x).
Right: other methods on 3,000 rows with 4 and 100 columns, direct
kernel; one thread gives 1.0x-5.3x, 16 threads gives
2.2x-26x.](benchmarks_files/figure-html/dist-tabs-3.png)

Table

| method | size | base R | 1 thr direct | 1 thr Gram | 16 thr direct | 16 thr Gram |
|:---|:---|---:|---:|---:|---:|---:|
| euclidean | 1,000 x 2 | 0.003 s | 3.0x | 3.0x | 3.0x | 3.0x |
| euclidean | 1,000 x 4 | 0.003 s | 3.0x | 1.5x | 3.0x | 3.0x |
| euclidean | 1,000 x 8 | 0.006 s | 3.0x | 6.0x | 5.0x | 0.5x |
| euclidean | 1,000 x 16 | 0.010 s | 3.3x | 5.0x | 9.0x | 0.8x |
| euclidean | 1,000 x 32 | 0.018 s | 4.5x | 9.0x | 19x | 1.6x |
| euclidean | 1,000 x 100 | 0.059 s | 5.4x | 15x | 20x | 4.5x |
| euclidean | 1,000 x 500 | 0.365 s | 6.9x | 24x | 23x | 19x |
| euclidean | 3,000 x 2 | 0.029 s | 1.1x | 1.4x | 1.6x | 3.5x |
| euclidean | 3,000 x 4 | 0.037 s | 1.6x | 1.7x | 2.2x | 0.2x |
| euclidean | 3,000 x 8 | 0.056 s | 2.0x | 2.7x | 3.4x | 0.5x |
| euclidean | 3,000 x 16 | 0.097 s | 2.9x | 4.4x | 5.7x | 0.9x |
| euclidean | 3,000 x 32 | 0.177 s | 3.9x | 7.1x | 9.4x | 1.6x |
| euclidean | 3,000 x 100 | 0.561 s | 5.1x | 16x | 26x | 3.5x |
| euclidean | 3,000 x 500 | 3.568 s | 7.4x | 33x | 44x | 20x |
| euclidean | 10,000 x 3 | 0.392 s | 1.0x | 1.4x | 3.8x | 4.5x |
| euclidean | 10,000 x 50 | 3.332 s | 4.7x | 9.5x | 25x | 2.1x |
| binary | 3,000 x 4 | 0.124 s | 3.4x | \- | 6.5x | \- |
| binary | 3,000 x 100 | 3.535 s | 57x | \- | 168x | \- |
| canberra | 3,000 x 4 | 0.050 s | 1.2x | \- | 2.8x | \- |
| canberra | 3,000 x 100 | 0.857 s | 1.2x | \- | 6.7x | \- |
| manhattan | 3,000 x 4 | 0.036 s | 1.6x | \- | 2.2x | \- |
| manhattan | 3,000 x 100 | 0.574 s | 5.3x | \- | 26x | \- |
| maximum | 3,000 x 4 | 0.037 s | 1.4x | \- | 2.2x | \- |
| maximum | 3,000 x 100 | 0.626 s | 3.6x | \- | 20x | \- |
| minkowski | 3,000 x 4 | 0.136 s | 1.0x | \- | 6.2x | \- |
| minkowski | 3,000 x 100 | 1.329 s | 1.1x | \- | 7.1x | \- |

The `binary` rows in this table are the direct kernel, not the bit-based
algorithm
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
uses for binary distances; see the next section. A “-” is a time too
short to measure.

## Scaling, time series and binary distances

- [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
  and binary
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  are bit-for-bit identical to base R on all three machines.
- [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) is
  slower than [`acf()`](https://rdrr.io/r/stats/acf.html) below about 32
  lags on the Mac and about 128 lags on the Linux servers, because the
  FFT has a fixed cost. With `path = "auto"` it hands anything under 128
  lags to [`acf()`](https://rdrr.io/r/stats/acf.html).
- [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
  with a 3-term filter is about break-even (0.7x-1.1x on one thread), so
  `path = "auto"` keeps filters shorter than 8 terms in
  [`filter()`](https://rdrr.io/r/stats/filter.html). Long filters gain
  most from threads: 21x-47x at 501 terms.
- [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
  gains most on the Mac (6.0x-8.2x), less on x86 (2.5x-4.3x) and ARM
  (1.6x-1.9x).
- [`scale()`](https://rdrr.io/r/base/scale.html) and
  [`acf()`](https://rdrr.io/r/stats/acf.html) are not threaded, so only
  one-thread results are shown for them. On the Mac the threaded results
  are from the OpenMP build (8 threads).

&nbsp;

- Mac
- ARM (Axion)
- x86 (Xeon)

![Four small charts, Mac, of speedup over base R, log scales. Top left,
acf() on 100,000 points against the number of lags, one thread: 0.5x at
8 lags, 2.4x at 128 lags and 110x at 5,000 lags. Top right, filter() on
a million points against filter length: 0.9x at 3 terms; 9.9x on one
thread and 21x on 8 threads at 501 terms. Bottom left, scale(), one
thread: 6.0x-8.2x. Bottom right, binary dist() on 3,000 rows against
columns: 41x-329x on one thread and 130x-960x on 8
threads.](benchmarks_files/figure-html/misc-tabs-1.png)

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

![Four small charts, ARM (Axion), of speedup over base R, log scales.
Top left, acf() on 100,000 points against the number of lags, one
thread: 0.4x at 8 lags, 1.4x at 128 lags and 35x at 5,000 lags. Top
right, filter() on a million points against filter length: 0.7x at 3
terms; 4.6x on one thread and 47x on 16 threads at 501 terms. Bottom
left, scale(), one thread: 1.6x-1.9x. Bottom right, binary dist() on
3,000 rows against columns: 37x-247x on one thread and 51x-799x on 16
threads.](benchmarks_files/figure-html/misc-tabs-2.png)

Table

| function | size | base R | 1 thread | 16 threads | difference from base R |
|:---|:---|---:|---:|---:|:---|
| scale() | 10000x50 | 0.0245 s | 1.6x | same | identical |
| scale() | 20000x500 | 0.5660 s | 1.8x | same | identical |
| scale() | 1e+06x5 | 0.2800 s | 1.9x | same | identical |
| acf() | n=1e5 lag=8 | 0.0041 s | 0.4x | same | 5e-15 |
| acf() | n=1e5 lag=16 | 0.0046 s | 0.5x | same | 5e-15 |
| acf() | n=1e5 lag=32 | 0.0057 s | 0.6x | same | 5e-15 |
| acf() | n=1e5 lag=64 | 0.0078 s | 0.8x | same | 5e-15 |
| acf() | n=1e5 lag=128 | 0.0121 s | 1.4x | same | 5e-15 |
| acf() | n=1e5 lag=1000 | 0.0700 s | 7.9x | same | 5e-15 |
| acf() | n=1e5 lag=5000 | 0.3300 s | 35.4x | same | 5e-15 |
| acf() | 4 series n=2e4 lag=500 | 0.1090 s | 10.0x | same | 2e-16 |
| filter() | n=1e6 k=3 | 0.0066 s | 0.7x | 1.0x | 0e+00 |
| filter() | n=1e6 k=13 | 0.0228 s | 1.8x | 3.4x | 0e+00 |
| filter() | n=1e6 k=101 | 0.1730 s | 4.0x | 19.2x | 0e+00 |
| filter() | n=1e6 k=501 | 0.8530 s | 4.6x | 46.7x | 0e+00 |
| dist(method = “binary”) | 3000x20 | 0.4520 s | 36.5x | 51.3x | identical |
| dist(method = “binary”) | 3000x100 | 2.5150 s | 135.9x | 228.7x | identical |
| dist(method = “binary”) | 3000x1000 | 28.3760 s | 246.7x | 799.1x | identical |

![Four small charts, x86 (Xeon), of speedup over base R, log scales. Top
left, acf() on 100,000 points against the number of lags, one thread:
0.3x at 8 lags, 1.1x at 128 lags and 38x at 5,000 lags. Top right,
filter() on a million points against filter length: 1.1x at 3 terms;
3.7x on one thread and 24x on 16 threads at 501 terms. Bottom left,
scale(), one thread: 2.5x-4.3x. Bottom right, binary dist() on 3,000
rows against columns: 14x-127x on one thread and 58x-572x on 16
threads.](benchmarks_files/figure-html/misc-tabs-3.png)

Table

| function | size | base R | 1 thread | 16 threads | difference from base R |
|:---|:---|---:|---:|---:|:---|
| scale() | 10000x50 | 0.0114 s | 2.5x | same | identical |
| scale() | 20000x500 | 0.4690 s | 4.3x | same | identical |
| scale() | 1e+06x5 | 0.2040 s | 3.8x | same | identical |
| acf() | n=1e5 lag=8 | 0.0038 s | 0.3x | same | 4e-15 |
| acf() | n=1e5 lag=16 | 0.0044 s | 0.4x | same | 4e-15 |
| acf() | n=1e5 lag=32 | 0.0056 s | 0.5x | same | 4e-15 |
| acf() | n=1e5 lag=64 | 0.0082 s | 0.7x | same | 4e-15 |
| acf() | n=1e5 lag=128 | 0.0122 s | 1.1x | same | 4e-15 |
| acf() | n=1e5 lag=1000 | 0.0810 s | 8.1x | same | 4e-15 |
| acf() | n=1e5 lag=5000 | 0.3880 s | 37.6x | same | 4e-15 |
| acf() | 4 series n=2e4 lag=500 | 0.1270 s | 11.8x | same | 3e-16 |
| filter() | n=1e6 k=3 | 0.0094 s | 1.1x | 1.2x | 0e+00 |
| filter() | n=1e6 k=13 | 0.0252 s | 1.5x | 2.9x | 0e+00 |
| filter() | n=1e6 k=101 | 0.2210 s | 3.2x | 12.1x | 0e+00 |
| filter() | n=1e6 k=501 | 1.2050 s | 3.7x | 23.6x | 0e+00 |
| dist(method = “binary”) | 3000x20 | 0.6220 s | 13.8x | 57.9x | identical |
| dist(method = “binary”) | 3000x100 | 3.4390 s | 41.9x | 325.4x | identical |
| dist(method = “binary”) | 3000x1000 | 43.6360 s | 126.8x | 572.0x | identical |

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
