# Benchmarks

Timings are from an Apple Silicon Mac running R 4.5.2 with OpenBLAS
0.3.31. Each value is the median of at least three runs. “1 thread”
means `OMP_NUM_THREADS=1` (Homebrew’s OpenBLAS is built with OpenMP and
ignores `OPENBLAS_NUM_THREADS`); “all cores” is OpenBLAS’s default.
Speedup is the time for base R divided by the time for `blockqr`, so
above 1 means `blockqr` is faster.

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

The raw data are in
[`inst/bench/results.csv`](https://github.com/ian-flores/blockqr/blob/main/inst/bench/results.csv),
and the benchmark scripts are next to it.
