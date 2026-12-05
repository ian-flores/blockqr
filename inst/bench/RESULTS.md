# blockqr benchmark results

Machine: Apple Silicon Mac, R 4.5.2 (Homebrew), OpenBLAS 0.3.31.
Each cell is the median of >= 3 runs. Raw data: `results.csv` (QR / lm.fit
kernels) and `results_models.csv` (full `lm()` / `glm()` calls).
Runs: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` ("1"; Homebrew's OpenBLAS uses
OpenMP and ignores `OPENBLAS_NUM_THREADS` alone) and OpenBLAS default threads
("default").

Speedup = time(base R) / time(method); > 1 means faster than base R.
`dqrdc2` = `qr(x, LAPACK = FALSE)`; `dgeqp3` = `qr(x, LAPACK = TRUE)`
(different pivoting, no rank detection -- shown for reference only).
The `bqr*` columns force the blocked path (no small-problem fallback).

## Summary

* Blocking alone (single thread): 2-4x faster than `dqrdc2` for p >= 200,
  break-even around p ~ 50, 0.6x (slower) at p = 10.
* With multithreaded OpenBLAS at n = 1e5: 8-17x (nb = 32) faster than `dqrdc2` for
  p >= 200. Part of that is base R getting *slower* with threads: `dqrdc2`
  only issues level-1 BLAS calls, and OpenBLAS threading overhead roughly
  doubles its run time at n = 1e5 (see the threading table). Against the
  best base R configuration (`dqrdc2`, 1 thread) the blocked code with
  threads (nb = 32) is 3.4-7.9x faster at n = 1e5, p >= 200.
* The blocked code is faster than LAPACK's `dgeqp3` in almost every cell
  while keeping R's limited-pivoting semantics.
* Small problems lose (p <= 50 with n <= 1e4; p = 200 with n = 1e3 under
  threads). Hence the default `path = "auto"` fallback in
  `bqr_use_blocked()`: blocked only when `p >= 64` and `n * p^2 >= 2e8`.
  (n = 1e5, p = 50 is roughly break-even, 0.85-1.05x single-threaded, so it
  stays with base R.)
  Every grid cell that rule sends to the blocked path is a win in both
  thread configurations, for both the QR and the least-squares kernel.
* On Linux with a multithreaded BLAS, very tall matrices need one more
  condition (`p >= 300` or `n / p <= 300`, options `blockqr.tall_max` and
  `blockqr.tall_p_min`); see "Tall matrices with BLAS threads on Linux".
* Rank-deficient ("aliased") designs show the same pattern as random ones.

## Full model fits (n = 1e5, p = 200)

| threads | lm() | blm() | speedup | glm() binomial | glm(method = bqr_glm.fit) | speedup |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 1.40 s | 0.78 s | 1.8x | 5.55 s | 3.19 s | 1.7x |
| default | 2.90 s | 0.58 s | 5.0x | 10.70 s | 2.29 s | 4.7x |

The full-model gain is smaller than the kernel gain because `model.frame`
and `model.matrix` (and IRLS bookkeeping for glm) are not accelerated.

## Tall matrices with BLAS threads on Linux (`bench_tall.R`)

GCP c4a-standard-16 (ARM, Axion) and c4-standard-16 (x86, Xeon), Ubuntu
24.04, R 4.6.2, OpenBLAS pthread with its default 16 threads; median of 3
runs. Raw data: `gcp/{arm,x86}/tall-qr-default.csv` (and
`tall-qr-extra-default.csv` on x86), 1 thread in `tall-qr-1.csv`;
`run_cutoffs.sh` runs everything. Speedups are base time / blocked time
(`qr()` vs `bqr(path = "blocked")`, `.lm.fit()` vs
`bqr_lm_fit(path = "blocked")`); "auto" is the new rule's choice.

On Linux, OpenBLAS's threads make base R's `dqrdc2` and `Cdqrls` faster
(on the Mac they make them slower), while the blocked panels' many level-2
BLAS calls gain less. Least squares is the tighter of the two kernels.
With fewer than 300 columns the blocked fit wins up to n / p = 300
(1.02-1.29x on x86), is about even at 400 and loses above that (down to
0.59x); from 300 columns it wins at every height measured (1.18-3.81x, up
to n / p = 3,333). Hence, when `openblas_get_num_threads()` (or the
FlexiBLAS/MKL/BLIS equivalent) reports more than one thread on Linux,
`path = "auto"` also requires `p >= 300` or `n / p <= 300`. Every case
below that the rule sends to the blocked path is a win; the rest now run
base R's code (1.00x).

x86, 16 BLAS threads:

| n | p | n/p | qr() | bqr | .lm.fit() | blocked LS | auto |
|---|---|---|---|---|---|---|---|
| 20,000 | 100 | 200 | 0.055 s | 1.25x | 0.043 s | 1.16x | blocked |
| 30,000 | 100 | 300 | 0.067 s | 1.14x | 0.051 s | 1.02x | blocked |
| 40,000 | 100 | 400 | 0.053 s | 1.13x | 0.061 s | 0.90x | base |
| 100,000 | 100 | 1,000 | 0.180 s | 0.87x | 0.165 s | 0.62x | base |
| 300,000 | 100 | 3,000 | 0.524 s | 0.87x | 0.472 s | 0.60x | base |
| 30,000 | 150 | 200 | 0.131 s | 1.44x | 0.117 s | 1.26x | blocked |
| 45,000 | 150 | 300 | 0.169 s | 1.25x | 0.161 s | 1.05x | blocked |
| 60,000 | 150 | 400 | 0.213 s | 1.17x | 0.193 s | 0.95x | base |
| 100,000 | 150 | 666 | 0.307 s | 0.98x | 0.280 s | 0.75x | base |
| 300,000 | 150 | 2,000 | 0.977 s | 1.06x | 0.870 s | 0.78x | base |
| 40,000 | 200 | 200 | 0.245 s | 1.57x | 0.224 s | 1.29x | blocked |
| 60,000 | 200 | 300 | 0.317 s | 1.37x | 0.296 s | 1.13x | blocked |
| 80,000 | 200 | 400 | 0.387 s | 1.26x | 0.357 s | 1.01x | base |
| 100,000 | 200 | 500 | 0.498 s | 1.20x | 0.446 s | 0.90x | base |
| 300,000 | 200 | 1,500 | 1.546 s | 1.25x | 1.399 s | 0.97x | base |
| 50,000 | 250 | 200 | 0.397 s | 1.66x | 0.372 s | 1.28x | blocked |
| 75,000 | 250 | 300 | 0.532 s | 1.45x | 0.496 s | 1.11x | blocked |
| 100,000 | 250 | 400 | 0.691 s | 1.36x | 0.633 s | 1.05x | base |
| 100,000 | 300 | 333 | 0.974 s | 1.59x | 0.906 s | 1.25x | blocked |
| 300,000 | 300 | 1,000 | 3.044 s | 1.64x | 2.855 s | 1.33x | blocked |
| 1,000,000 | 300 | 3,333 | 11.105 s | 1.72x | 10.421 s | 1.37x | blocked |
| 100,000 | 400 | 250 | 1.689 s | 2.03x | 1.614 s | 1.67x | blocked |
| 300,000 | 400 | 750 | 5.056 s | 2.01x | 4.879 s | 1.68x | blocked |
| 100,000 | 500 | 200 | 2.613 s | 2.47x | 2.490 s | 2.01x | blocked |
| 300,000 | 500 | 600 | 7.771 s | 2.40x | 7.366 s | 1.99x | blocked |
| 1,000,000 | 500 | 2,000 | 27.104 s | 2.40x | 26.018 s | 1.94x | blocked |
| 100,000 | 1000 | 100 | 10.540 s | 4.42x | 10.310 s | 3.81x | blocked |
| 300,000 | 1000 | 300 | 28.309 s | 3.85x | 27.871 s | 3.39x | blocked |

ARM, 16 BLAS threads:

| n | p | n/p | qr() | bqr | .lm.fit() | blocked LS | auto |
|---|---|---|---|---|---|---|---|
| 100,000 | 100 | 1,000 | 0.098 s | 0.82x | 0.104 s | 0.62x | base |
| 300,000 | 100 | 3,000 | 0.286 s | 0.78x | 0.309 s | 0.59x | base |
| 100,000 | 150 | 666 | 0.197 s | 1.03x | 0.206 s | 0.81x | base |
| 300,000 | 150 | 2,000 | 0.563 s | 0.99x | 0.566 s | 0.72x | base |
| 100,000 | 200 | 500 | 0.346 s | 1.37x | 0.346 s | 1.03x | base |
| 300,000 | 200 | 1,500 | 0.887 s | 1.18x | 0.912 s | 0.89x | base |
| 100,000 | 300 | 333 | 0.715 s | 1.89x | 0.717 s | 1.42x | blocked |
| 300,000 | 300 | 1,000 | 1.796 s | 1.58x | 1.827 s | 1.18x | blocked |
| 100,000 | 400 | 250 | 1.211 s | 2.34x | 1.221 s | 1.79x | blocked |
| 300,000 | 400 | 750 | 3.080 s | 1.95x | 3.084 s | 1.45x | blocked |
| 100,000 | 500 | 200 | 1.827 s | 2.74x | 1.841 s | 2.09x | blocked |
| 300,000 | 500 | 600 | 4.685 s | 2.28x | 4.608 s | 1.69x | blocked |
| 100,000 | 1000 | 100 | 7.121 s | 4.62x | 6.899 s | 3.52x | blocked |
| 300,000 | 1000 | 300 | 17.357 s | 3.71x | 17.087 s | 2.81x | blocked |

With one BLAS thread the blocked least squares wins at every one of these
shapes tried (n = 1e5 with p = 100-500, n = 3e5 with p = 100-200:
1.09-3.15x on ARM, 1.09-3.87x on x86), so the condition is not applied
there.

Whole models at 100,000 x 200 (16 BLAS threads), blocked code forced
("before", the old rule) and `path = "auto"` with the new rule ("after"):

| machine | lm() | blm() before | blm() after | glm() | bqr_glm.fit before | after |
|---|---:|---:|---:|---:|---:|---:|
| ARM | 0.454 s | 0.97x | 1.00x | 1.545 s | 1.01x | 1.01x |
| x86 | 0.613 s | 0.89x | 1.00x | 2.063 s | 0.95x | 1.01x |

BLAS thread detection (`gcp/*/blas-threads.txt`): the helper returned 16
by default on both servers, 1 under `OPENBLAS_NUM_THREADS=1`, and 1 and 4
after `RhpcBLASctl::blas_set_num_threads(1)` and `(4)` in a running
session; `tall_max` was then 300 by default and `Inf` with one thread.

## Reference BLAS (`bench_refblas.R`)

Speed of the blocked algorithm relative to base R (`qr()` and `.lm.fit()`;
above 1x means blockqr is faster), with `path = "blocked"`, on one core
of a Debian container (R from `r-base`, ARM64, Apple M-series host).
The two columns of each pair differ only in the BLAS, switched with
`update-alternatives`: OpenBLAS with one thread, or the netlib reference
BLAS (`libblas3`). Data in `refblas/`.

| n | p | QR, OpenBLAS | QR, reference | least squares, OpenBLAS | least squares, reference |
|---:|---:|---:|---:|---:|---:|
| 5,000 | 64 | 1.00x | 0.63x | 0.91x | 0.43x |
| 5,000 | 100 | 1.41x | 0.69x | 1.10x | 0.51x |
| 5,000 | 150 | 1.94x | 0.76x | 1.66x | 0.62x |
| 5,000 | 200 | 2.24x | 0.77x | 2.06x | 0.65x |
| 5,000 | 300 | 2.87x | 0.78x | 2.66x | 0.72x |
| 5,000 | 500 | 3.86x | 0.87x | 3.67x | 0.73x |
| 20,000 | 64 | 0.93x | 0.67x | 0.84x | 0.45x |
| 20,000 | 100 | 1.38x | 0.73x | 1.20x | 0.51x |
| 20,000 | 150 | 1.85x | 0.83x | 1.68x | 0.60x |
| 20,000 | 200 | 2.30x | 0.83x | 2.03x | 0.69x |
| 20,000 | 300 | 2.89x | 0.86x | 2.62x | 0.76x |
| 20,000 | 500 | 3.85x | 0.86x | 3.48x | 0.83x |
| 100,000 | 64 | 0.92x | 0.68x | 0.83x | 0.44x |
| 100,000 | 100 | 1.29x | 0.73x | 1.13x | 0.56x |
| 100,000 | 150 | 1.91x | 0.73x | 1.69x | 0.58x |
| 100,000 | 200 | 2.24x | 0.79x | 1.99x | 0.69x |

With the reference BLAS the blocked code is slower at every size: its
`dgemm`/`dtrmm` calls are plain loops, so blocking buys nothing and the
extra work of forming the block reflectors is pure cost. Base R does not
slow down as much, because `dqrdc2` uses only level-1 BLAS. Since
0.1.0 `path = "auto"` therefore leaves QR and model fits to base R when
the reference BLAS is detected (`blockqr.fast_blas`). The other kernels
keep their speed in the same container: `bcor()` 38-47x (n = 2,000-100,000,
p = 50-1,000) and euclidean `bdist()` 3.3-10x, manhattan 3.2-19x.


## Covariance and correlation (`bench_cov.R`)

Raw data: `cov-1.csv`, `cov-default.csv`. `bcor()`/`bcov()` with
`path = "blocked"` vs `stats::cor()`/`cov()`; max abs difference <= 7e-16
in every cell.

| case | n | p | base, 1 thr | speedup 1 thr | speedup default |
|---|---:|---:|---:|---:|---:|
| cor | 1e3 | 5 | <0.1 ms | 1.1x | 1.1x |
| cor | 1e4 | 25 | 4.6 ms | 3.9x | 3.9x |
| cor | 1e4 | 100 | 65 ms | 10.4x | 10.4x |
| cor | 1e4 | 500 | 1.58 s | 21.4x | 30.5x |
| cor | 1e5 | 100 | 0.67 s | 10.8x | 10.8x |
| cov | 2e4 | 500 | 3.19 s | 22.1x | 34.5x |
| cor(x, y), y 200 cols | 2e4 | 500 | 2.61 s | 18.8x | 29.8x |
| cor complete.obs | 2e4 | 500 | 3.06 s | 21.6x | 29.3x |
| cor pairwise.complete.obs, 2% NA | 5e3 | 300 | 0.53 s | 5.0x | 10.3x |
| cor pairwise.complete.obs, 2% NA | 2e4 | 500 | 5.87 s | 5.3x | 14.5x |
| cor spearman | 2e4 | 200 | 0.93 s | 2.1x | 2.2x |

Every cell is a win, so the `path = "auto"` cutoff
(`n * ncol(x) * ncol(y) >= 1e5`, option `blockqr.cov_work_min`) only exists
to keep tiny problems bit-identical to base R.

## Distances (`bench_dist.R`)

Raw data: `dist-noomp-1.csv` (default macOS build, no OpenMP, 1 thread),
`dist-omp-8.csv` (built with gcc-15 `-fopenmp`, 8 threads, default BLAS
threads). "direct" = tiled kernel, "gram" = BLAS Gram path (euclidean
only). Max relative difference from `stats::dist()` <= 2e-15.

| method | n | p | base | 1 thr direct | 1 thr gram | 8 thr direct | 8 thr gram |
|---|---:|---:|---:|---:|---:|---:|---:|
| euclidean | 3000 | 2 | 13 ms | 1.0x | 1.9x | 4.7x | 2.3x |
| euclidean | 3000 | 16 | 71 ms | 2.6x | 7.9x | 15.2x | 6.3x |
| euclidean | 3000 | 100 | 0.48 s | 4.0x | 17.1x | 36.8x | 39.9x |
| euclidean | 3000 | 500 | 2.99 s | 5.2x | 24.9x | 32.7x | 71.7x |
| euclidean | 10000 | 50 | 2.48 s | 3.3x | 13.7x | 40.0x | 20.7x |
| manhattan | 3000 | 100 | 0.44 s | 2.9x | - | 42.8x | - |
| maximum | 3000 | 100 | 0.59 s | 7.0x | - | 24.3x | - |
| canberra | 3000 | 100 | 0.91 s | 1.0x | - | 7.8x | - |
| binary | 3000 | 100 | 2.55 s | 0.9x | - | 7.2x | - |
| minkowski | 3000 | 100 | 1.82 s | 1.1x | - | 6.9x | - |

Default Gram cutoff (`blockqr.dist_gram_min`): 2 columns without OpenMP
threads; 1000 columns when running multithreaded under OpenMP, because on
a 16-core Linux x86 machine (GCP c4-standard-16) the threaded direct
kernel beat the Gram path at every width up to 500 columns (e.g. 26x vs
3.5x at 3000 x 100), while on Apple Silicon with 8 threads the Gram path
still won from about 100 columns, and on a 16-core ARM64 server (GCP
c4a-standard-16) it won up to about 100-300 columns (33x vs 20x at
3000 x 100, 49x vs 66x at 3000 x 500); hence 300 on Linux/ARM64.

A larger grid (`bench_dist_paths.R`, `gcp/*/dist-paths-16.csv`: 5,000,
10,000 and 20,000 rows by 4-500 columns, 16 threads) confirms both
cutoffs; Gram time / direct time:

| machine | n | p = 4 | 16 | 64 | 100 | 200 | 300 | 500 |
|---|---|---|---|---|---|---|---|---|
| arm | 5,000 | 0.55 | 0.83 | 0.58 | 0.91 | 0.84 | 0.66 | 0.66 |
| arm | 10,000 | 2.72 | 2.14 | 1.40 | 0.93 | 1.44 | 0.70 | 0.48 |
| arm | 20,000 | 4.01 | 3.60 | 2.26 | 1.68 | 1.10 | 0.78 | 0.54 |
| x86 | 5,000 | 7.15 | 8.33 | 5.42 | 4.83 | 2.74 | 4.07 | 1.46 |
| x86 | 10,000 | 19.45 | 11.47 | 9.18 | 6.34 | 3.85 | 2.03 | 1.38 |
| x86 | 20,000 | 27.76 | 22.48 | 13.64 | 7.27 | 4.22 | 2.92 | 1.95 |

On ARM the Gram path is ahead at 5,000 rows at most widths, but by a few
hundredths of a second; from 10,000 rows the direct kernel wins below
200-300 columns and the Gram path from 300. On x86 the threaded Gram path
loses everywhere (the BLAS's 16 threads and `bdist()`'s 16 compete), so
1,000 stays. Single-threaded (`dist-paths-1.csv`, 10,000 rows) the Gram
path wins from 16 columns (0.13-0.74 of the direct time) and is even at 4
(1.09-1.11), so the cutoff of 2 without threads stays. A range (Gram
below some width, direct above) is not needed: no grid showed the direct
kernel ahead at large widths with the Gram path ahead below.

## Scaling, time series and binary distance (`bench_misc.R`)

Raw data: `misc-noomp-1.csv` (no OpenMP, 1 thread), `misc-omp-8.csv`
(gcc-15 `-fopenmp`, 8 threads). `err` is the max absolute difference
(for scale and binary: 1 if not `identical()`).

| kernel | size | base | 1 thread | 8 threads | err |
|---|---|---:|---:|---:|---:|
| scale | 10000 x 50 | 11 ms | 7.0x | - | identical |
| scale | 20000 x 500 | 0.26 s | 8.2x | - | identical |
| scale | 1e6 x 5 | 97 ms | 6.0x | - | identical |
| acf | n = 1e5, lag 8 | 3 ms | 0.5x | - | 5e-15 |
| acf | n = 1e5, lag 32 | 7 ms | 1.2x | - | 5e-15 |
| acf | n = 1e5, lag 64 | 10 ms | 1.5x | - | 5e-15 |
| acf | n = 1e5, lag 1000 | 0.17 s | 28.7x | - | 5e-15 |
| acf | n = 1e5, lag 5000 | 0.66 s | 110x | - | 5e-15 |
| acf | 4 series, n = 2e4, lag 500 | 0.20 s | 23.5x | - | 3e-16 |
| filter | n = 1e6, k = 3 | 6 ms | 0.9x | 1.2x | 0 |
| filter | n = 1e6, k = 13 | 20 ms | 3.1x | 3.1x | 0 |
| filter | n = 1e6, k = 101 | 0.15 s | 8.3x | 11.6x | 0 |
| filter | n = 1e6, k = 501 | 0.71 s | 9.9x | 20.6x | 0 |
| dist binary | 3000 x 20 | 0.45 s | 41x | 130x | identical |
| dist binary | 3000 x 100 | 2.56 s | 140x | 478x | identical |
| dist binary | 3000 x 1000 | 29.3 s | 329x | 960x | identical |

Defaults that follow: `bacf()` uses the FFT from lag 128
(`blockqr.acf_fft_min_lag`; break-even was about lag 32 here but about lag
128 on a GCP c4-standard-16 Intel Xeon); `bfilter()` needs >= 8 coefficients
(`blockqr.filter_min_len`).

## Kernel tables


#### threads = 1, design = aliased

| n | p | dqrdc2 (s) | bqr nb16 | bqr nb32 | bqr nb64 | dgeqp3 | .lm.fit (s) | bqr_lm_fit nb32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10000 | 50 | 0.0086 | 1.21x | 0.92x | 0.71x | 0.99x | 0.0098 | 0.93x |
| 10000 | 200 | 0.1185 | 2.40x | 2.08x | 1.52x | 1.30x | 0.1295 | 2.04x |
| 10000 | 500 | 0.7640 | 3.44x | 3.29x | 2.82x | 1.88x | 0.7580 | 3.41x |

#### threads = 1, design = random

| n | p | dqrdc2 (s) | bqr nb16 | bqr nb32 | bqr nb64 | dgeqp3 | .lm.fit (s) | bqr_lm_fit nb32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1000 | 10 | 0.0001 | 0.62x | 0.58x | 0.60x | 1.11x | 0.0001 | 0.62x |
| 1000 | 50 | 0.0007 | 1.10x | 0.90x | 0.66x | 1.03x | 0.0008 | 0.84x |
| 1000 | 200 | 0.0086 | 2.10x | 1.82x | 1.38x | 1.18x | 0.0091 | 1.70x |
| 1000 | 500 | 0.0478 | 2.52x | 2.74x | 2.34x | 1.27x | 0.0560 | 2.03x |
| 1000 | 1000 | 0.1625 | 3.16x | 3.21x | 2.45x | 1.38x | 0.1605 | 2.90x |
| 10000 | 10 | 0.0007 | 0.63x | 0.67x | 0.69x | 0.97x | 0.0010 | 0.73x |
| 10000 | 50 | 0.0085 | 1.22x | 0.97x | 0.72x | 0.90x | 0.0095 | 0.85x |
| 10000 | 200 | 0.1115 | 2.59x | 2.24x | 1.64x | 1.29x | 0.1130 | 1.97x |
| 10000 | 500 | 0.7300 | 3.54x | 3.48x | 3.03x | 1.63x | 0.7750 | 3.30x |
| 10000 | 1000 | 2.9980 | 3.93x | 4.08x | 4.27x | 1.75x | 3.1200 | 4.08x |
| 100000 | 10 | 0.0059 | 0.65x | 0.65x | 0.66x | 0.92x | 0.0093 | 0.74x |
| 100000 | 50 | 0.0890 | 1.32x | 1.05x | 0.74x | 0.93x | 0.0930 | 0.85x |
| 100000 | 200 | 1.1050 | 2.31x | 2.06x | 1.47x | 0.88x | 1.2170 | 1.88x |
| 100000 | 500 | 7.0530 | 3.43x | 3.46x | 2.82x | 1.31x | 6.9630 | 3.07x |
| 100000 | 1000 | 29.6020 | 3.13x | 3.18x | 3.95x | 1.81x | 27.5480 | 3.85x |

#### threads = default, design = aliased

| n | p | dqrdc2 (s) | bqr nb16 | bqr nb32 | bqr nb64 | dgeqp3 | .lm.fit (s) | bqr_lm_fit nb32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10000 | 50 | 0.0094 | 1.05x | 0.85x | 0.70x | 0.72x | 0.0101 | 0.87x |
| 10000 | 200 | 0.1165 | 1.35x | 1.55x | 1.49x | 1.39x | 0.1225 | 1.40x |
| 10000 | 500 | 0.7690 | 1.77x | 2.85x | 2.61x | 2.23x | 0.7400 | 2.34x |

#### threads = default, design = random

| n | p | dqrdc2 (s) | bqr nb16 | bqr nb32 | bqr nb64 | dgeqp3 | .lm.fit (s) | bqr_lm_fit nb32 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1000 | 10 | 0.0001 | 0.62x | 0.62x | 0.62x | 0.50x | 0.0001 | 0.63x |
| 1000 | 50 | 0.0007 | 0.94x | 0.80x | 0.64x | 0.25x | 0.0008 | 0.76x |
| 1000 | 200 | 0.0084 | 0.49x | 0.60x | 0.57x | 0.35x | 0.0088 | 0.43x |
| 1000 | 500 | 0.0458 | 2.05x | 1.72x | 1.47x | 1.09x | 0.0470 | 2.01x |
| 1000 | 1000 | 0.1500 | 4.17x | 4.37x | 2.71x | 1.62x | 0.1520 | 4.59x |
| 10000 | 10 | 0.0006 | 0.64x | 0.64x | 0.64x | 0.50x | 0.0009 | 0.70x |
| 10000 | 50 | 0.0078 | 1.20x | 0.95x | 0.70x | 0.84x | 0.0090 | 0.90x |
| 10000 | 200 | 0.1095 | 1.52x | 1.70x | 1.68x | 1.42x | 0.1115 | 1.62x |
| 10000 | 500 | 0.7300 | 1.62x | 2.41x | 2.93x | 1.35x | 0.7340 | 2.35x |
| 10000 | 1000 | 2.8460 | 2.25x | 3.34x | 4.43x | 2.63x | 2.8820 | 3.74x |
| 100000 | 10 | 0.0111 | 1.17x | 1.21x | 1.17x | 1.86x | 0.0146 | 1.12x |
| 100000 | 50 | 0.1760 | 3.06x | 2.70x | 2.35x | 3.51x | 0.2070 | 2.67x |
| 100000 | 200 | 2.6440 | 8.16x | 8.06x | 6.69x | 5.55x | 2.5510 | 6.66x |
| 100000 | 500 | 15.0470 | 10.88x | 13.69x | 11.99x | 7.12x | 15.4400 | 8.24x |
| 100000 | 1000 | 64.4470 | 15.48x | 17.27x | 19.04x | 9.25x | not run | not run |

#### Threading: time(1 thread) / time(default threads), random design

| n | p | dqrdc2 | bqr nb32 | bqr nb64 | dgeqp3 | best bqr (MT) vs dqrdc2 (1T) |
|---:|---:|---:|---:|---:|---:|---:|
| 1000 | 10 | 1.03x | 1.09x | 1.07x | 0.46x | 0.64x |
| 1000 | 50 | 1.03x | 0.92x | 1.00x | 0.25x | 0.97x |
| 1000 | 200 | 1.01x | 0.33x | 0.42x | 0.30x | 0.60x |
| 1000 | 500 | 1.04x | 0.66x | 0.65x | 0.90x | 2.14x |
| 1000 | 1000 | 1.08x | 1.48x | 1.20x | 1.27x | 4.74x |
| 10000 | 10 | 1.11x | 1.07x | 1.03x | 0.57x | 0.72x |
| 10000 | 50 | 1.08x | 1.07x | 1.05x | 1.01x | 1.30x |
| 10000 | 200 | 1.02x | 0.77x | 1.05x | 1.12x | 1.73x |
| 10000 | 500 | 1.00x | 0.69x | 0.97x | 0.83x | 2.93x |
| 10000 | 1000 | 1.05x | 0.86x | 1.09x | 1.58x | 4.67x |
| 100000 | 10 | 0.53x | 0.99x | 0.94x | 1.07x | 0.64x |
| 100000 | 50 | 0.51x | 1.30x | 1.61x | 1.91x | 1.55x |
| 100000 | 200 | 0.42x | 1.63x | 1.90x | 2.63x | 3.41x |
| 100000 | 500 | 0.47x | 1.86x | 1.99x | 2.56x | 6.42x |
| 100000 | 1000 | 0.46x | 2.50x | 2.21x | 2.35x | 8.75x |
