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

## Across machines

The same benchmark scripts were run on three machines. Base R and
`blockqr` are timed on the same machine, so each speedup compares like
with like:

- **Apple Silicon Mac**: R 4.5.2 from Homebrew, OpenBLAS. The default
  macOS toolchain builds `blockqr` without OpenMP, so the “all cores”
  figures for [`filter()`](https://rdrr.io/r/stats/filter.html) and
  binary distances come from a separate build with gcc and 8 threads.
- **Google Axion (ARM)**: GCP `c4a-standard-16`, 16 cores, Ubuntu 24.04,
  R 4.6.2, OpenBLAS, built with OpenMP.
- **Intel Xeon (x86)**: GCP `c4-standard-16` (Xeon Platinum 8581C), 16
  cores, Ubuntu 24.04, R 4.6.2, OpenBLAS, built with OpenMP.

Speedup over base R, one thread / all cores:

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

Base R’s own time for the same cases, on one thread:

| case                           |    Mac | ARM (Axion) | x86 (Xeon) |
|:-------------------------------|-------:|------------:|-----------:|
| qr(), 100,000 x 1,000          |   30 s |        36 s |       42 s |
| lm(), 100,000 x 200            | 1.40 s |      1.60 s |     1.62 s |
| glm() logistic, 100,000 x 200  | 5.55 s |      7.01 s |     6.32 s |
| cor(), 10,000 x 500            | 1.64 s |        70 s |     1.22 s |
| cor(pairwise), 20,000 x 500    | 6.28 s |       330 s |     9.91 s |
| dist(), 3,000 x 500            | 2.99 s |      2.83 s |     3.57 s |
| dist(binary), 3,000 x 100      | 2.56 s |      2.52 s |     3.44 s |
| scale(), 20,000 x 500          | 0.26 s |      0.57 s |     0.47 s |
| acf(), n = 100,000, 1,000 lags | 0.17 s |       70 ms |      81 ms |
| filter(), n = 1e6, 101 terms   | 0.14 s |      0.17 s |     0.22 s |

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
- **Threaded distances depend on the machine.** On the x86 server the
  BLAS shortcut for euclidean distances was slower than
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)’s
  own threaded kernel at every width up to 500 columns once both ran 16
  threads; on the ARM server it still won up to a few hundred columns.
  The defaults follow that (1,000 and 300 columns).

## How large?

The grids above stop at about 10,000 rows. To see how far each function
scales, both GCP machines also ran much larger cases, each in a fresh R
process with a 25-minute limit, recording peak memory. Base R and
`blockqr` ran separately, and their results were compared afterwards at
10,000 fixed positions (the “difference” column, relative to the largest
value). The peak memory includes one extra copy of the result made by
the benchmark script itself, for base R and `blockqr` alike.

- Every result that base R finished matched it. The largest, a
  [`dist()`](https://rdrr.io/r/stats/dist.html) of 70,000 rows (2.4
  billion distances, a 20 GB long vector), took about a minute in base R
  and a few seconds in `blockqr`.
- On the ARM server base R did not finish four of the correlations in 25
  minutes (its `long double` sums are slow there, see above), so those
  rows show only a lower bound on the speedup and no difference. The
  same cases finished on x86 and matched.
- A binary [`dist()`](https://rdrr.io/r/stats/dist.html) of 50,000 rows
  took base R 24 minutes on ARM (and over 25 on x86); `blockqr` took
  about a second on ARM and three on x86.
- Memory is the same as base R for correlations of complete data,
  distances, and QR. Pairwise-complete correlations use up to about
  twice base R’s memory (they keep the zero-filled data, its squares and
  its missingness pattern), and so does
  [`acf()`](https://rdrr.io/r/stats/acf.html) (FFT workspace).
  [`scale()`](https://rdrr.io/r/base/scale.html) uses less.

### ARM (Axion), 16 cores, 64 GB

| case | base R | blockqr | speedup | peak memory, base / blockqr | difference |
|:---|---:|---:|---:|---:|---:|
| cor(), 100,000 x 1,000 | \> 25 min | 7.24 s | \> 207x | 1.5 / 1.6 GB | \- |
| cor(), 1,000,000 x 200 | 17.9 min | 15.13 s | 71x | 3.0 / 3.0 GB | 1e-17 |
| cor(), 20,000 x 5,000 | \> 25 min | 8.51 s | \> 176x | 1.5 / 2.2 GB | \- |
| cor(pairwise), 100,000 x 500 | \> 25 min | 1.58 s | \> 947x | 0.8 / 1.6 GB | \- |
| cor(pairwise), 20,000 x 2,000 | \> 25 min | 2.48 s | \> 604x | 0.7 / 1.5 GB | \- |
| dist(), 20,000 x 100 | 22.30 s | 1.05 s | 21x | 3.8 / 3.8 GB | 6e-16 |
| dist(), 30,000 x 500 | 6.8 min | 2.53 s | 161x | 8.6 / 8.6 GB | 1e-15 |
| dist(), 70,000 x 20 (2.4 billion distances) | 55.46 s | 1.58 s | 35x | 45.7 / 45.7 GB | 2e-16 |
| dist(manhattan), 30,000 x 50 | 24.66 s | 0.55 s | 45x | 8.5 / 8.5 GB | 7e-16 |
| dist(binary), 50,000 x 200 | 24.4 min | 1.11 s | 1317x | 23.4 / 23.4 GB | 0e+00 |
| scale(), 10,000,000 x 50 | 32.18 s | 14.93 s | 2.2x | 16.2 / 13.1 GB | 0e+00 |
| scale(), 1,000,000 x 1,000 | 1.2 min | 29.96 s | 2.4x | 32.3 / 26.1 GB | 0e+00 |
| acf(), n = 100,000,000, 1,000 lags | 1.3 min | 25.40 s | 3.2x | 4.5 / 7.9 GB | 4e-13 |
| acf(), n = 10,000,000, 10,000 lags | 1.3 min | 1.88 s | 41x | 0.5 / 0.8 GB | 1e-13 |
| filter(), n = 100,000,000, 101 terms | 17.57 s | 1.28 s | 14x | 2.7 / 3.4 GB | 0e+00 |
| filter(), n = 10,000,000, 1,001 terms | 17.10 s | 0.42 s | 41x | 0.4 / 0.4 GB | 0e+00 |
| qr(), 100,000 x 2,000 | 26.31 s | 3.79 s | 6.9x | 5.3 / 5.3 GB | 3e-15 |
| .lm.fit(), 1,000,000 x 500 | 13.46 s | 9.09 s | 1.5x | 7.6 / 8.3 GB | 3e-15 |

### x86 (Xeon), 16 cores, 64 GB

| case | base R | blockqr | speedup | peak memory, base / blockqr | difference |
|:---|---:|---:|---:|---:|---:|
| cor(), 100,000 x 1,000 | 1.3 min | 1.02 s | 76x | 1.5 / 1.6 GB | 1e-17 |
| cor(), 1,000,000 x 200 | 32.84 s | 2.27 s | 14x | 3.0 / 3.0 GB | 1e-17 |
| cor(), 20,000 x 5,000 | 6.4 min | 2.04 s | 190x | 1.5 / 2.2 GB | 3e-17 |
| cor(pairwise), 100,000 x 500 | 52.78 s | 1.31 s | 40x | 0.8 / 1.6 GB | 2e-16 |
| cor(pairwise), 20,000 x 2,000 | 2.8 min | 1.96 s | 85x | 0.7 / 1.5 GB | 1e-16 |
| dist(), 20,000 x 100 | 29.71 s | 6.35 s | 4.7x | 3.8 / 3.8 GB | 6e-16 |
| dist(), 30,000 x 500 | 6.6 min | 17.49 s | 23x | 8.6 / 8.6 GB | 1e-15 |
| dist(), 70,000 x 20 (2.4 billion distances) | 1.1 min | 2.71 s | 24x | 45.7 / 45.7 GB | 2e-16 |
| dist(manhattan), 30,000 x 50 | 27.81 s | 0.95 s | 29x | 8.5 / 8.5 GB | 7e-16 |
| dist(binary), 50,000 x 200 | \> 25 min | 3.25 s | \> 462x | 7.1 / 23.4 GB | \- |
| scale(), 10,000,000 x 50 | 39.66 s | 5.97 s | 6.6x | 16.2 / 13.1 GB | 0e+00 |
| scale(), 1,000,000 x 1,000 | 55.31 s | 11.86 s | 4.7x | 32.3 / 26.1 GB | 0e+00 |
| acf(), n = 100,000,000, 1,000 lags | 2.4 min | 1.4 min | 1.8x | 4.5 / 7.9 GB | 4e-13 |
| acf(), n = 10,000,000, 10,000 lags | 1.3 min | 2.91 s | 28x | 0.5 / 0.8 GB | 1e-13 |
| filter(), n = 100,000,000, 101 terms | 22.69 s | 2.44 s | 9.3x | 2.7 / 3.4 GB | 0e+00 |
| filter(), n = 10,000,000, 1,001 terms | 24.36 s | 1.04 s | 23x | 0.4 / 0.4 GB | 0e+00 |
| qr(), 100,000 x 2,000 | 42.65 s | 6.33 s | 6.7x | 5.3 / 5.3 GB | 3e-15 |
| .lm.fit(), 1,000,000 x 500 | 25.93 s | 13.37 s | 1.9x | 7.6 / 8.3 GB | 1e-15 |

## Other packages

Other packages also make these computations fast. On the x86 server,
each at its default threading as you would call it, and with the largest
difference from base R’s result (relative to the largest value;
`differs` means a different `NA` pattern or a different column dropped
as aliased):

**cor(), 10,000 x 500**

| implementation | seconds | vs base R | difference from base R |
|:---------------|:--------|:----------|:-----------------------|
| base R         | 1.236   | 1.0x      | identical              |
| blockqr::bcor  | 0.068   | 18.2x     | 4e-17                  |
| Rfast::cora    | 0.117   | 10.6x     | 1e-14                  |
| coop::pcor     | 0.049   | 25.2x     | 3e-17                  |

**cor(pairwise), 20,000 x 300**

| implementation             | seconds | vs base R | difference from base R |
|:---------------------------|:--------|:----------|:-----------------------|
| base R                     | 3.549   | 1.0x      | identical              |
| blockqr::bcor              | 0.155   | 22.9x     | 7e-16                  |
| coop::pcor(use = pairwise) | 0.379   | 9.4x      | 4e-16                  |

**cor(spearman), 20,000 x 200**

| implementation        | seconds | vs base R | difference from base R |
|:----------------------|:--------|:----------|:-----------------------|
| base R                | 1.087   | 1.0x      | identical              |
| blockqr::bcor         | 0.078   | 13.9x     | 2e-18                  |
| Rfast::cora(colRanks) | 0.467   | 2.3x      | 7e-16                  |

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

**dist(binary), 3,000 x 100**

| implementation        | seconds | vs base R | difference from base R |
|:----------------------|:--------|:----------|:-----------------------|
| base R                | 3.440   | 1.0x      | identical              |
| blockqr::bdist        | 0.011   | 312.7x    | identical              |
| parallelDist::parDist | 0.361   | 9.5x      | identical              |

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

**glm.fit logistic, 50,000 x 100**

| implementation          | seconds | vs base R | difference from base R |
|:------------------------|:--------|:----------|:-----------------------|
| base R                  | 0.607   | 1.0x      | identical              |
| blockqr::bqr_glm.fit    | 0.741   | 0.8x      | 8e-16                  |
| fastglm::fastglm        | 0.898   | 0.7x      | 4e-15                  |
| speedglm::speedglm.wfit | 0.236   | 2.6x      | 1e-15                  |

**scale(), 20,000 x 500**

| implementation     | seconds | vs base R | difference from base R |
|:-------------------|:--------|:----------|:-----------------------|
| base R             | 0.523   | 1.0x      | identical              |
| blockqr::bscale    | 0.090   | 5.8x      | identical              |
| Rfast::standardise | 0.228   | 2.3x      | 6e-15                  |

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

## How much do timings vary?

The grids above report the median of a few runs per case. To see how
stable that is, the key cases were run 15 times each on another x86
server of the same type, alternating base R and `blockqr` so that a slow
moment on the machine affects both (all cores):

| case | base R | blockqr | speedup | range over 15 runs |
|:---|:---|:---|:---|:---|
| qr(), 100,000 x 1,000 | 10.268 s | 2.474 s | 4.2x | 4.1-4.2x |
| lm(), 100,000 x 200 | 0.452 s | 0.514 s | 0.9x | 0.9-0.9x |
| glm() logistic, 100,000 x 200 | 2.509 s | 2.736 s | 0.9x | 0.9-0.9x |
| cor(), 10,000 x 500 | 1.223 s | 0.048 s | 25.5x | 24.0-26.1x |
| cor(pairwise), 20,000 x 500 | 9.855 s | 0.267 s | 37.0x | 35.9-38.9x |
| dist(), 3,000 x 500 | 3.541 s | 0.080 s | 44.2x | 43.1-44.9x |
| dist(binary), 3,000 x 100 | 3.457 s | 0.023 s | 150.3x | 143.8-157.6x |
| scale(), 20,000 x 500 | 0.579 s | 0.112 s | 5.2x | 5.1-5.3x |
| acf(), n = 100,000, 1,000 lags | 0.080 s | 0.007 s | 11.4x | 9.1-11.6x |
| filter(), n = 1,000,000, 101 terms | 0.221 s | 0.009 s | 24.6x | 22.5-28.3x |

Run to run, timings on an otherwise idle server vary by a few percent,
so the speedups in this article are stable to about that. They do vary
between machines (above), and on a busy machine. On this 16-core Linux
server [`lm.fit()`](https://rdrr.io/r/stats/lmfit.html) and
[`glm.fit()`](https://rdrr.io/r/stats/glm.html) at 100,000 x 200 are
slightly *slower* with `blockqr`: OpenBLAS starts its 16 threads for
each of the many small matrix products in the QR panel and they spend
more time synchronizing than computing. With one thread, or on macOS,
`blockqr` is faster for the same fits.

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

`cor(x, y)` has 200 columns in `y`. Pairwise-complete data have 2% of
values missing at random. Spearman is limited by ranking the data, which
is not sped up.

## Distances

[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
against [`dist()`](https://rdrr.io/r/stats/dist.html). “direct” is the
cache-tiled kernel used for every method; “Gram” is the BLAS path used
for euclidean distances on finite data. By default
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
uses the Gram path from 2 columns, or, when it runs multithreaded under
OpenMP, from 1,000 columns (300 on Linux on ARM64). On a 16-core x86
Linux server the threaded direct kernel beat the Gram path at every
width up to 500 columns (the BLAS’s threads and
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)’s
own threads compete); on a 16-core ARM64 server the Gram path still won
up to about 100-300 columns.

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
  lags on this machine (about 128 lags on a Linux x86 server), because
  the FFT has a fixed cost. With `path = "auto"` it hands anything under
  128 lags to [`acf()`](https://rdrr.io/r/stats/acf.html).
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
