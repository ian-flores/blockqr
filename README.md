# blockqr

<!-- badges: start -->
[![R-CMD-check](https://github.com/ian-flores/blockqr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ian-flores/blockqr/actions/workflows/R-CMD-check.yaml)
[![R-universe](https://ian-flores.r-universe.dev/blockqr/badges/version)](https://ian-flores.r-universe.dev/blockqr)
<!-- badges: end -->

**Faster drop-ins for base R's number crunching: same results, often 5-50x faster.**

[![Watch the two-minute explainer: cor() and bcor() race on 10,000 rows by 1,000 columns; bcor() finishes in 0.46 seconds](https://ian-flores.github.io/blockqr/blockqr-explainer.jpg)](https://ian-flores.github.io/blockqr/blockqr-explainer.mp4)

*Two-minute explainer, with sound: why base R is slow here, what `blockqr`
does instead, and two timed examples.*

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

Install `blockqr` from [R-universe](https://ian-flores.r-universe.dev/blockqr),
which has prebuilt binaries for Windows and macOS, so no compiler is needed
there. On Linux this command builds from source and needs the usual build
tools (e.g. `r-base-dev`):

```r
install.packages("blockqr",
                 repos = c("https://ian-flores.r-universe.dev",
                           "https://cloud.r-project.org"))
```

Or install the development version from GitHub. `blockqr` contains C code,
so this builds it from source and needs a compiler: Rtools on Windows, the
Xcode command line tools on macOS (`xcode-select --install`), and the usual
build tools (e.g. `r-base-dev`) on Linux.

```r
# install.packages("remotes")
remotes::install_github("ian-flores/blockqr")
```

```r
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
| `cor()` and `cov()` | 10,000 x 500 | 19x | 30x |
| `dist()`, euclidean | 3,000 x 500 | 25x | 72x |
| `scale()` | 20,000 x 500 | 8x | 7x |
| `acf()` | 100,000 values, 1,000 lags | 29x | 23x |
| `filter()` | 1,000,000 values, 101 terms | 8x | 12x |

The "all cores" figures for `dist()` and `filter()` need a build with
OpenMP (here gcc); the default macOS toolchain builds without it, and
there those two run on one thread. The
[benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html)
compare three machines, including two 16-core Linux servers.

## Use it in packages you already have

Other packages call `lm()`, `cor()` and `dist()` themselves, and you
cannot edit them. One call switches them all for the session:

```r
blockqr::blockqr_enable()    # lm(), glm(), qr(), cor(), dist(), ... now run blockqr
blockqr::blockqr_disable()   # back to base R
```

Put the first line in your `.Rprofile` to have it on in every session.
[Get started](https://ian-flores.github.io/blockqr/articles/blockqr.html#everywhere-at-once-blockqr_enable)
shows how to check that a call went through `blockqr`, and what is not
covered.

`blockqr` is not on CRAN. `blockqr_enable()` changes functions inside the
`stats` and `base` namespaces, which CRAN's policies do not allow
(`R CMD check` notes its `unlockBinding()` call). A CRAN release would
need `blockqr_enable()` moved to a companion package.

## Where it helps

| your problem | use | worked example |
|---|---|---|
| Regression with many-level factors, splines or interactions: a few hundred model-matrix columns, tens of thousands of rows | `blm()`, `bqr_glm.fit()` | [example](https://ian-flores.github.io/blockqr/articles/large-model.html) |
| Correlating many variables, with or without missing values | `bcor()`, `bcov()` | [example](https://ian-flores.github.io/blockqr/articles/ex-correlation.html) |
| Clustering or nearest neighbors on a few thousand observations or more | `bdist()` | [example](https://ian-flores.github.io/blockqr/articles/ex-clustering.html) |
| Standardizing a large matrix, autocorrelation at many lags, wide moving averages | `bscale()`, `bacf()`, `bfilter()` | [get started](https://ian-flores.github.io/blockqr/articles/blockqr.html) |

It does not help with small data, with models that have many rows but
only a handful of columns, or with many small models fitted in a loop. In
those cases `blockqr` passes the work to base R, so nothing is lost.

The QR and model fits (`blm()`, `bqr()`, `bqr_glm.fit()`) also need an
optimized BLAS such as OpenBLAS, MKL or Apple's Accelerate. With R's
default reference BLAS (on Windows, and in CRAN's macOS build) they stay
at base R's speed, while the other functions keep their speedups. The
[OpenBLAS and OpenMP](https://ian-flores.github.io/blockqr/articles/blas-openmp.html)
guide shows how to check which BLAS you have and how to switch.

## Learn more

* [Get started](https://ian-flores.github.io/blockqr/articles/blockqr.html): every function on a small example
* [OpenBLAS and OpenMP](https://ian-flores.github.io/blockqr/articles/blas-openmp.html): how to check what you have and what each one buys you
* [Compatibility](https://ian-flores.github.io/blockqr/articles/compatibility.html): what "same results" means, the known differences, and how it is checked
* [How it works](https://ian-flores.github.io/blockqr/articles/internals.html): the algorithms, and why other fast packages are not drop-ins

License: GPL (>= 2). The argument handling of each drop-in is adapted from
R's `stats` and `base` packages.
