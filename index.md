# blockqr

**Faster drop-ins for base R’s number crunching: same results, often
5-50x faster.**

A lot of base R’s numerical core still works the way it did decades ago:
one column, one pair or one lag at a time. That pattern cannot use what
makes modern hardware fast. Your optimized BLAS (OpenBLAS, MKL, Apple
Accelerate) and your extra CPU cores barely help it. On big data,
threads can even make it *slower*.

`blockqr` started with the QR decomposition behind
[`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html) and now covers more of base
R. Each function is a drop-in with the same arguments and the same
results, including `NA` handling, attributes, errors and warnings:

| base R | blockqr | how |
|----|----|----|
| [`lm()`](https://rdrr.io/r/stats/lm.html), [`glm.fit()`](https://rdrr.io/r/stats/glm.html), [`qr()`](https://rdrr.io/r/base/qr.html) | [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md), [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md), [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md) | blocked Householder QR with R’s exact pivoting rules |
| [`cor()`](https://rdrr.io/r/stats/cor.html), [`cov()`](https://rdrr.io/r/stats/cor.html), [`var()`](https://rdrr.io/r/stats/cor.html) | [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md) | one BLAS matrix product instead of a loop over pairs |
| [`dist()`](https://rdrr.io/r/stats/dist.html) | [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) | BLAS products for euclidean, cache tiling and threads for the rest, bit tricks for binary |
| [`scale()`](https://rdrr.io/r/base/scale.html) | [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md) | one pass per column, bit-for-bit identical |
| [`acf()`](https://rdrr.io/r/stats/acf.html) | [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) | fast Fourier transforms |
| [`filter()`](https://rdrr.io/r/stats/filter.html) | [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md) | vectorized, threaded convolution |

Small inputs are passed straight to base R, so they run exactly as
before.

## Who it is for

For models, you will notice the difference when a model has **hundreds
of columns and tens of thousands of rows or more**: factors with many
levels, spline bases, fixed effects, or the same model refitted inside a
bootstrap or simulation. For correlations and distances, gains start at
a few dozen columns. For [`acf()`](https://rdrr.io/r/stats/acf.html), at
a hundred lags or so; for
[`filter()`](https://rdrr.io/r/stats/filter.html), at filters of about
ten terms.

## Usage

``` r

# install.packages("remotes")
remotes::install_github("ian-flores/blockqr")

library(blockqr)

# Models: same arguments and results as lm() and glm()
mpg_model <- blm(mpg ~ wt + hp + factor(cyl), data = mtcars)     # lm()
summary(mpg_model)
anova(mpg_model)
transmission_model <- glm(am ~ wt + hp, family = binomial, data = mtcars,
                          method = "bqr_glm.fit")                # glm()

# A data matrix: rows are observations, columns are variables
measurements <- matrix(rnorm(5000 * 200), nrow = 5000, ncol = 200)
correlations  <- bcor(measurements)                              # cor()
covariances   <- bcov(measurements, use = "pairwise.complete.obs")  # cov()
distances     <- bdist(measurements[1:1000, ])                   # dist()
standardized  <- bscale(measurements)                            # scale()
decomposition <- bqr(measurements)                               # qr()

# A long time series
signal       <- arima.sim(list(ar = 0.7), n = 1e6)
signal_acf   <- bacf(signal, lag.max = 1000, plot = FALSE)       # acf()
moving_avg   <- bfilter(signal, rep(1 / 101, 101))               # filter()
```

## How much faster

### Linear models

Apple Silicon, OpenBLAS, n = 100,000 rows, 200 columns. Speedup is
relative to base R with the same thread setting:

|  | 1 thread | all cores |
|----|---:|---:|
| [`lm()`](https://rdrr.io/r/stats/lm.html) vs [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) | 1.8x | 5.0x |
| [`glm()`](https://rdrr.io/r/stats/glm.html) (logistic) vs `method = bqr_glm.fit` | 1.7x | 4.7x |
| QR decomposition alone, 1,000 columns | 3.2x | 17.3x |

See
[Benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html)
for the full grid, including where blocking does *not* pay off. Note
that base R’s QR itself gets about 2x *slower* with a multithreaded
BLAS, so against base R’s best setting (one thread)
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) on all
cores is 2.4x faster. On 16-core Linux servers (GCP, x86 and ARM) the
one-thread gains are similar, but base R’s QR *does* speed up with
threads there, so on all cores very tall, moderately wide fits (100,000
x 200) are roughly even with base R; from 500 columns `blockqr` is 2-4x
faster again. See [Across
machines](https://ian-flores.github.io/blockqr/articles/benchmarks.html#across-machines).

### Correlation and covariance

[`cor()`](https://rdrr.io/r/stats/cor.html) and
[`cov()`](https://rdrr.io/r/stats/cor.html) compute one dot product per
pair of columns.
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
[`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md) and
[`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
centre the data once and get every pair from a single matrix
multiplication, with the same results, `NA` handling and warnings.
20,000 rows, 500 columns:

|  | 1 thread | all cores |
|----|---:|---:|
| [`cor()`](https://rdrr.io/r/stats/cor.html) / [`cov()`](https://rdrr.io/r/stats/cor.html) vs [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) / [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md) | 22x | 34x |
| `cor(use = "pairwise.complete.obs")` | 5.3x | 14.5x |
| `cor(method = "spearman")` (ranking dominates) | 2.1x | 2.2x |

### Distances

[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
returns the same `"dist"` object as
[`dist()`](https://rdrr.io/r/stats/dist.html). 3,000 rows; “8 threads”
needs a compiler with OpenMP (standard on Linux and Windows, not in the
default macOS toolchain):

|                                                     |  1 thread | 8 threads |
|-----------------------------------------------------|----------:|----------:|
| euclidean, 100 / 500 columns                        | 17x / 25x | 40x / 72x |
| manhattan, 100 columns                              |      2.9x |       43x |
| maximum, 100 columns                                |      7.0x |       24x |
| canberra / minkowski, 100 columns                   |       ~1x |      7-8x |
| binary (bit-packed, identical results), 100 columns |      140x |      480x |

### Scaling and time series

|  | 1 thread | 8 threads |
|----|---:|---:|
| [`scale()`](https://rdrr.io/r/base/scale.html), 20,000 x 500 (bit-identical) | 8.2x | 8.2x |
| [`acf()`](https://rdrr.io/r/stats/acf.html), n = 100,000, lag.max = 1,000 | 29x | 29x |
| [`filter()`](https://rdrr.io/r/stats/filter.html), n = 1,000,000, 101-term moving average | 8.3x | 11.6x |

## Why not another fast package?

Other packages are fast too, but they usually change something besides
speed: which columns a rank-deficient regression drops (RcppEigen,
fastglm, speedglm), how missing values are handled, or the shape of the
result. `blockqr` keeps base R’s exact rules and return values, so it
can be swapped in without re-checking any results. See [Why
blockqr](https://ian-flores.github.io/blockqr/articles/why.html).

## Learn more

- [Getting
  started](https://ian-flores.github.io/blockqr/articles/blockqr.html):
  every function on a small example
- Examples: [a large
  regression](https://ian-flores.github.io/blockqr/articles/large-model.html)
  and [correlation and clustering on a large
  matrix](https://ian-flores.github.io/blockqr/articles/large-matrix.html)
- [Why blockqr](https://ian-flores.github.io/blockqr/articles/why.html):
  the problem, and why base R cannot simply switch to LAPACK
- [Benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html):
  all functions, one and many threads
- [Compatibility with base
  R](https://ian-flores.github.io/blockqr/articles/compatibility.html):
  what is guaranteed and what the tests check
- [Validation](https://ian-flores.github.io/blockqr/articles/validation.html):
  random inputs, R’s own regression tests, other packages’ test suites,
  accuracy against exact answers, sanitizers and three BLAS libraries
- [How it
  works](https://ian-flores.github.io/blockqr/articles/internals.html):
  the algorithms

License: GPL (\>= 2). The argument handling of each drop-in is adapted
from R’s `stats` and `base` packages.
