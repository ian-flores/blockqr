# blockqr

<!-- badges: start -->
[![R-CMD-check](https://github.com/ian-flores/blockqr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ian-flores/blockqr/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

**Faster drop-ins for base R's number crunching: same results, often 5-50x faster.**

Much of base R's numerical core works one column, one pair or one lag at
a time, which an optimized BLAS and extra CPU cores barely help. `blockqr`
does the same computations in a form modern hardware runs fast. Each
function takes the same arguments as the one it replaces and returns the
same result, including `NA` handling, attributes, errors and warnings:

| base R | blockqr |
|---|---|
| `lm()`, `glm.fit()`, `qr()` | `blm()`, `bqr_glm.fit()`, `bqr()` |
| `cor()`, `cov()`, `var()` | `bcor()`, `bcov()`, `bvar()` |
| `dist()` | `bdist()` |
| `scale()` | `bscale()` |
| `acf()` | `bacf()` |
| `filter()` | `bfilter()` |

Small inputs are passed straight to base R, so they run exactly as before.

## Usage

```r
# install.packages("remotes")
remotes::install_github("ian-flores/blockqr")

library(blockqr)

fit <- blm(mpg ~ wt + hp + factor(cyl), data = mtcars)           # lm()
fit <- glm(am ~ wt + hp, family = binomial, data = mtcars,
           method = "bqr_glm.fit")                               # glm()

x <- matrix(rnorm(5000 * 200), nrow = 5000)
bcor(x)                                                          # cor()
bdist(x[1:1000, ])                                               # dist()
bscale(x)                                                        # scale()
```

## How much faster

Speedup over base R on an Apple Silicon Mac with OpenBLAS:

| | size | 1 thread | all cores |
|---|---|---:|---:|
| `lm()` and `glm()` | 100,000 x 200 | 1.8x | 5x |
| `qr()` | 100,000 x 1,000 | 3.2x | 17x |
| `cor()` and `cov()` | 20,000 x 500 | 22x | 34x |
| `dist()`, euclidean | 3,000 x 500 | 25x | 72x |
| `scale()` | 20,000 x 500 | 8x | 8x |
| `acf()` | 100,000 values, 1,000 lags | 29x | 29x |
| `filter()` | 1,000,000 values, 101 terms | 8x | 12x |

Models gain from a few hundred columns and tens of thousands of rows;
correlations and distances gain from a few dozen columns. The
[benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html)
cover other sizes and machines, including where `blockqr` does not help.

## Learn more

* [Get started](https://ian-flores.github.io/blockqr/articles/blockqr.html): every function on a small example
* [Compatibility](https://ian-flores.github.io/blockqr/articles/compatibility.html): what "same results" means, the known differences, and how it is checked
* [How it works](https://ian-flores.github.io/blockqr/articles/internals.html): the algorithms, and why other fast packages are not drop-ins

License: GPL (>= 2). The argument handling of each drop-in is adapted from
R's `stats` and `base` packages.
