# blockqr

<!-- badges: start -->
[![R-CMD-check](https://github.com/ian-flores/blockqr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ian-flores/blockqr/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

**Same `lm()` and `glm()` results, about 2x faster on big models on one core, more with several.**

Almost all the time `lm()` and `glm()` spend on a large model goes into one
step: a QR decomposition written in the LINPACK style of the late 1970s.
It works through the matrix one column at a time. That pattern cannot use
what makes modern linear algebra fast. Your optimized BLAS (OpenBLAS, MKL,
Apple Accelerate) and your extra CPU cores barely help it. On big data,
threads can even make it *slower*.

`blockqr` does the same decomposition in blocks of columns, so most of the
work becomes matrix-matrix multiplication, which fast BLAS libraries are
built for. The answers do not change: same coefficients, same `NA` for
aliased terms, same `anova()` table, same `"lm"` object.

## Who it is for

You will notice the difference when a model has **hundreds of columns and
tens of thousands of rows or more**. Typical cases are factors with many
levels, spline bases, fixed effects, or the same model refitted inside a
bootstrap or simulation. Small models are passed straight to base R, so
they run exactly as before.

## Usage

```r
# install.packages("remotes")
remotes::install_github("ian-flores/blockqr")

library(blockqr)

fit <- blm(y ~ ., data = d)                      # instead of lm()
summary(fit); anova(fit); predict(fit, newdata)  # everything works as usual

gfit <- glm(y ~ ., binomial, d, method = bqr_glm.fit)  # plugs into glm()

q <- bqr(X)                                      # instead of qr(X)
qr.coef(q, y)

r <- bcor(X)                                     # instead of cor(X)
r <- bcor(X, use = "pairwise.complete.obs")      # every use = option works
d <- bdist(X)                                    # instead of dist(X)
s <- bscale(X)                                   # instead of scale(X)
a <- bacf(series, lag.max = 1000)                # instead of acf()
f <- bfilter(series, rep(1 / 101, 101))          # instead of filter()
```

## How much faster

Apple Silicon, OpenBLAS, n = 100,000 rows, 200 columns. Speedup is relative to base R with the same thread setting:

| | 1 thread | all cores |
|---|---:|---:|
| `lm()` vs `blm()` | 1.8x | 5.0x |
| `glm()` (logistic) vs `method = bqr_glm.fit` | 1.7x | 4.7x |
| QR decomposition alone, 1,000 columns | 3.2x | 17.3x |

See [Benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html)
for the full grid, including where blocking does *not* pay off.
Note that base R's QR itself gets about 2x *slower* with a multithreaded BLAS,
so against base R's best setting (one thread) `blm()` on all cores is 2.4x faster.

### Correlation and covariance

`cor()` and `cov()` compute one dot product per pair of columns. `bcor()`,
`bcov()` and `bvar()` centre the data once and get every pair from a single
matrix multiplication, with the same results, `NA` handling and warnings.
20,000 rows, 500 columns:

| | 1 thread | all cores |
|---|---:|---:|
| `cor()` / `cov()` vs `bcor()` / `bcov()` | 22x | 34x |
| `cor(use = "pairwise.complete.obs")` | 5.3x | 14.5x |
| `cor(method = "spearman")` (ranking dominates) | 2.1x | 2.2x |

### Distances

`bdist()` returns the same `"dist"` object as `dist()`. 3,000 rows; "8
threads" needs a compiler with OpenMP (standard on Linux and Windows, not
in the default macOS toolchain):

| | 1 thread | 8 threads |
|---|---:|---:|
| euclidean, 100 / 500 columns | 17x / 25x | 40x / 72x |
| manhattan, 100 columns | 2.9x | 43x |
| maximum, 100 columns | 7.0x | 24x |
| canberra / minkowski, 100 columns | ~1x | 7-8x |
| binary (bit-packed, identical results), 100 columns | 140x | 480x |

### Scaling and time series

| | 1 thread | 8 threads |
|---|---:|---:|
| `scale()`, 20,000 x 500 (bit-identical) | 8.2x | 8.2x |
| `acf()`, n = 100,000, lag.max = 1,000 | 29x | 29x |
| `filter()`, n = 1,000,000, 101-term moving average | 8.3x | 11.6x |

## Why not RcppEigen, fastglm or speedglm?

They are fast, but they choose which columns to drop differently from
`lm()`. On a rank-deficient model (a dummy-variable trap, or a term that
duplicates another) they can drop a different term, give different `NA`s,
and produce a different sequential `anova()`. `blockqr` reproduces R's
exact rules, so it can be swapped in without re-checking any results. See
[Why blockqr](https://ian-flores.github.io/blockqr/articles/why.html).

## Learn more

* [Why blockqr](https://ian-flores.github.io/blockqr/articles/why.html): the problem, and why base R cannot simply switch to LAPACK
* [Benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html)
* [Compatibility with base R](https://ian-flores.github.io/blockqr/articles/compatibility.html): what is guaranteed and what the tests check
* [How it works](https://ian-flores.github.io/blockqr/articles/internals.html): the algorithm

License: GPL (>= 2). The fitting code is adapted from R's `stats` package.
