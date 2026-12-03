# Benchmarks

Timings are from an Apple Silicon Mac running R 4.5.2 with OpenBLAS
0.3.31. Each value is the median of at least three runs. “1 thread”
means `OMP_NUM_THREADS=1` (Homebrew’s OpenBLAS is built with OpenMP and
ignores `OPENBLAS_NUM_THREADS`); “all cores” is OpenBLAS’s default.
Speedup is the time for base R divided by the time for `blockqr`, so
above 1 means `blockqr` is faster.

The page covers the QR decomposition and model fits first, then
correlation, distances, scaling and time series. The functions other
than QR were timed with the same machine and R; where threads matter, “8
threads” is a build with OpenMP (gcc-15 `-fopenmp`), because the default
macOS toolchain builds without it.

## Speedup of the QR decomposition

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
  [`glm()`](https://rdrr.io/r/stats/glm.html) use. (n = 100,000, p = 50
  is roughly break-even and stays with base R.) The chart forces the
  blocked path everywhere, to show where the cutoff comes from.

## Whole model fits

n = 100,000 rows, p = 200 columns:

| threads   |   lm() |  blm() | speedup | glm() logistic | bqr_glm.fit | speedup |
|:----------|-------:|-------:|--------:|---------------:|------------:|--------:|
| 1 thread  | 1.40 s | 0.78 s |    1.8x |         5.55 s |      3.19 s |    1.7x |
| all cores | 2.90 s | 0.58 s |    5.0x |        10.70 s |      2.29 s |    4.7x |

The whole-model gain is smaller than the QR gain, because building the
model frame and model matrix (and the IRLS bookkeeping in
[`glm()`](https://rdrr.io/r/stats/glm.html)) is not sped up.

## Full table

| threads | n | p | qr() (s) | bqr() (s) | qr(LAPACK = TRUE) speedup | bqr() speedup |
|:---|:---|---:|---:|---:|---:|---:|
| 1 thread | 1,000 | 10 | 0.0001 | 0.0001 | 1.11x | 0.58x |
| 1 thread | 1,000 | 50 | 0.0007 | 0.0008 | 1.03x | 0.90x |
| 1 thread | 1,000 | 200 | 0.0086 | 0.0047 | 1.18x | 1.82x |
| 1 thread | 1,000 | 500 | 0.0478 | 0.0174 | 1.27x | 2.74x |
| 1 thread | 1,000 | 1000 | 0.1625 | 0.0506 | 1.38x | 3.21x |
| 1 thread | 10,000 | 10 | 0.0007 | 0.0010 | 0.97x | 0.67x |
| 1 thread | 10,000 | 50 | 0.0085 | 0.0088 | 0.90x | 0.97x |
| 1 thread | 10,000 | 200 | 0.1115 | 0.0498 | 1.29x | 2.24x |
| 1 thread | 10,000 | 500 | 0.7300 | 0.2100 | 1.63x | 3.48x |
| 1 thread | 10,000 | 1000 | 2.9980 | 0.7350 | 1.75x | 4.08x |
| 1 thread | 100,000 | 10 | 0.0059 | 0.0090 | 0.92x | 0.65x |
| 1 thread | 100,000 | 50 | 0.0890 | 0.0847 | 0.93x | 1.05x |
| 1 thread | 100,000 | 200 | 1.1050 | 0.5360 | 0.88x | 2.06x |
| 1 thread | 100,000 | 500 | 7.0530 | 2.0390 | 1.31x | 3.46x |
| 1 thread | 100,000 | 1000 | 29.6020 | 9.3130 | 1.81x | 3.18x |
| all cores | 1,000 | 10 | 0.0001 | 0.0001 | 0.50x | 0.62x |
| all cores | 1,000 | 50 | 0.0007 | 0.0008 | 0.25x | 0.80x |
| all cores | 1,000 | 200 | 0.0084 | 0.0142 | 0.35x | 0.60x |
| all cores | 1,000 | 500 | 0.0458 | 0.0266 | 1.09x | 1.72x |
| all cores | 1,000 | 1000 | 0.1500 | 0.0343 | 1.62x | 4.37x |
| all cores | 10,000 | 10 | 0.0006 | 0.0009 | 0.50x | 0.64x |
| all cores | 10,000 | 50 | 0.0078 | 0.0082 | 0.84x | 0.95x |
| all cores | 10,000 | 200 | 0.1095 | 0.0643 | 1.42x | 1.70x |
| all cores | 10,000 | 500 | 0.7300 | 0.3030 | 1.35x | 2.41x |
| all cores | 10,000 | 1000 | 2.8460 | 0.8510 | 2.63x | 3.34x |
| all cores | 100,000 | 10 | 0.0111 | 0.0092 | 1.86x | 1.21x |
| all cores | 100,000 | 50 | 0.1760 | 0.0653 | 3.51x | 2.70x |
| all cores | 100,000 | 200 | 2.6440 | 0.3280 | 5.55x | 8.06x |
| all cores | 100,000 | 500 | 15.0470 | 1.0990 | 7.12x | 13.69x |
| all cores | 100,000 | 1000 | 64.4470 | 3.7320 | 9.25x | 17.27x |

`qr(LAPACK = TRUE)` is shown only for reference. It pivots differently
and does not detect rank, so [`lm()`](https://rdrr.io/r/stats/lm.html)
cannot use it. `blockqr` is faster than it in almost every case.

## Correlation and covariance

[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) /
[`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
against [`cor()`](https://rdrr.io/r/stats/cor.html) /
[`cov()`](https://rdrr.io/r/stats/cor.html), with the fast kernel forced
(`path = "blocked"`). Largest absolute difference from base R in any
cell: 7e-16.

![Two line charts of bcor()'s speedup over cor() against the number of
columns p, on log scales, one line per row count n. Speedup rises from
about 1.1-1.3x at 5 columns to about 4x at 25, 10x at 100 and 18-21x at
500 columns with one thread, reaching 25-30x at 500 columns with all
cores.](benchmarks_files/figure-html/cor-plot-1.png)

Speedup grows with the number of columns, because base R’s cost per pair
of columns is a full pass over the data while the BLAS product reuses
each column from cache. (The n = 100,000 line stops at 100 columns;
larger sizes were not run.) Other cases:

| case                       | size         | base R | 1 thread | all cores |
|:---------------------------|:-------------|-------:|---------:|----------:|
| cov, everything            | 20,000 x 500 | 3.19 s |    22.1x |     34.5x |
| cor(x, y), everything      | 20,000 x 500 | 2.59 s |    18.9x |     31.2x |
| cor, complete.obs          | 20,000 x 500 | 3.03 s |    21.3x |     32.6x |
| cor, pairwise.complete.obs | 5,000 x 300  | 0.52 s |     5.0x |     12.5x |
| cor, pairwise.complete.obs | 20,000 x 500 | 5.87 s |     5.3x |     14.5x |
| spearman, everything       | 20,000 x 200 | 0.95 s |     2.1x |      2.2x |

`cor(x, y)` has 200 columns in `y`. Pairwise-complete data have 2% of
values missing at random. Spearman is limited by ranking the data, which
is not sped up.

## Distances

[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
against [`dist()`](https://rdrr.io/r/stats/dist.html). “direct” is the
cache-tiled kernel used for every method; “Gram” is the BLAS path used
for euclidean distances on finite data. By default
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
uses the Gram path from 2 columns, or from 64 columns when it runs
multithreaded under OpenMP, which is where the two cross over below.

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

Largest relative difference from
[`dist()`](https://rdrr.io/r/stats/dist.html): 2e-15. Very small timings
(a few milliseconds) are noisy. Binary distances are compared separately
below, because they use a different algorithm.

## Scaling, time series and binary distances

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

- [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
  and binary
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  are bit-for-bit identical to base R.
- [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) is
  slower than [`acf()`](https://rdrr.io/r/stats/acf.html) below about 32
  lags, because the FFT has a fixed cost. With `path = "auto"` it hands
  anything under 64 lags to [`acf()`](https://rdrr.io/r/stats/acf.html).
- [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
  with a 3-term filter is break-even, so `path = "auto"` keeps filters
  shorter than 8 terms in
  [`filter()`](https://rdrr.io/r/stats/filter.html).
- [`scale()`](https://rdrr.io/r/base/scale.html) and
  [`acf()`](https://rdrr.io/r/stats/acf.html) are not threaded (“same”).

## Raw data

The raw data are in
[`inst/bench/`](https://github.com/ian-flores/blockqr/tree/main/inst/bench):
`results.csv` and `results_models.csv` (QR and models), `cov-*.csv`,
`dist-*.csv` and `misc-*.csv`, with the scripts that produced them and
`SURVEY.md`, the survey that chose which base R functions to speed up.
