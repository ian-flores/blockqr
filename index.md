# blockqr

**Same [`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html) results, about 2x faster on
big models on one core, more with several.**

Almost all the time [`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html) spend on a large model goes
into one step: a QR decomposition written in the LINPACK style of the
late 1970s. It works through the matrix one column at a time. That
pattern cannot use what makes modern linear algebra fast. Your optimized
BLAS (OpenBLAS, MKL, Apple Accelerate) and your extra CPU cores barely
help it. On big data, threads can even make it *slower*.

`blockqr` does the same decomposition in blocks of columns, so most of
the work becomes matrix-matrix multiplication, which fast BLAS libraries
are built for. The answers do not change: same coefficients, same `NA`
for aliased terms, same [`anova()`](https://rdrr.io/r/stats/anova.html)
table, same `"lm"` object.

## Who it is for

You will notice the difference when a model has **hundreds of columns
and tens of thousands of rows or more**. Typical cases are factors with
many levels, spline bases, fixed effects, or the same model refitted
inside a bootstrap or simulation. Small models are passed straight to
base R, so they run exactly as before.

## Usage

``` r

# install.packages("remotes")
remotes::install_github("ian-flores/blockqr")

library(blockqr)

fit <- blm(y ~ ., data = d)                      # instead of lm()
summary(fit); anova(fit); predict(fit, newdata)  # everything works as usual

gfit <- glm(y ~ ., binomial, d, method = bqr_glm.fit)  # plugs into glm()

q <- bqr(X)                                      # instead of qr(X)
qr.coef(q, y)
```

## How much faster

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
cores is 2.4x faster.

## Why not RcppEigen, fastglm or speedglm?

They are fast, but they choose which columns to drop differently from
[`lm()`](https://rdrr.io/r/stats/lm.html). On a rank-deficient model (a
dummy-variable trap, or a term that duplicates another) they can drop a
different term, give different `NA`s, and produce a different sequential
[`anova()`](https://rdrr.io/r/stats/anova.html). `blockqr` reproduces
R’s exact rules, so it can be swapped in without re-checking any
results. See [Why
blockqr](https://ian-flores.github.io/blockqr/articles/why.html).

## Learn more

- [Why blockqr](https://ian-flores.github.io/blockqr/articles/why.html):
  the problem, and why base R cannot simply switch to LAPACK
- [Benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html)
- [Compatibility with base
  R](https://ian-flores.github.io/blockqr/articles/compatibility.html):
  what is guaranteed and what the tests check
- [How it
  works](https://ian-flores.github.io/blockqr/articles/internals.html):
  the algorithm
- [Toward an R Core
  patch](https://ian-flores.github.io/blockqr/articles/r-core.html)

License: GPL (\>= 2). The fitting code is adapted from R’s `stats`
package.
