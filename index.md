# blockqr

**Faster drop-ins for base R’s number crunching: same results, often
5-50x faster.**

[![Watch the two-minute explainer: cor() and bcor() race on 10,000 rows
by 1,000 columns; bcor() finishes in 0.46
seconds](https://ian-flores.github.io/blockqr/blockqr-explainer.jpg)](https://ian-flores.github.io/blockqr/blockqr-explainer.mp4)

*Two-minute explainer, with sound: why base R is slow here, what
`blockqr` does instead, and two timed examples.*

Much of base R’s numerical core works one column, one pair or one lag at
a time, which an optimized BLAS and extra CPU cores barely help.
`blockqr` does the same computations in a form modern hardware runs
fast. Each function takes the same arguments as the one it replaces and
returns the same result, including `NA` handling, attributes, errors and
warnings:

| base R | blockqr |
|----|----|
| [`lm()`](https://rdrr.io/r/stats/lm.html), [`glm.fit()`](https://rdrr.io/r/stats/glm.html), [`qr()`](https://rdrr.io/r/base/qr.html) | [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md), [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md), [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md) |
| [`cor()`](https://rdrr.io/r/stats/cor.html), [`cov()`](https://rdrr.io/r/stats/cor.html), [`var()`](https://rdrr.io/r/stats/cor.html) | [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md) |
| [`dist()`](https://rdrr.io/r/stats/dist.html) | [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) |
| [`scale()`](https://rdrr.io/r/base/scale.html) | [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md) |
| [`acf()`](https://rdrr.io/r/stats/acf.html) | [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) |
| [`filter()`](https://rdrr.io/r/stats/filter.html) | [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md) |

Small inputs are passed straight to base R, so they run exactly as
before.

## Usage

Install `blockqr` from
[R-universe](https://ian-flores.r-universe.dev/blockqr), which has
prebuilt binaries for Windows and macOS, so no compiler is needed there.
On Linux this command builds from source and needs the usual build tools
(e.g. `r-base-dev`):

``` r

install.packages("blockqr",
                 repos = c("https://ian-flores.r-universe.dev",
                           "https://cloud.r-project.org"))
```

Or install the development version from GitHub. `blockqr` contains C
code, so this builds it from source and needs a compiler: Rtools on
Windows, the Xcode command line tools on macOS
(`xcode-select --install`), and the usual build tools
(e.g. `r-base-dev`) on Linux.

``` r

# install.packages("remotes")
remotes::install_github("ian-flores/blockqr")
```

``` r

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

|  | size | 1 thread | all cores |
|----|----|---:|---:|
| [`lm()`](https://rdrr.io/r/stats/lm.html) and [`glm()`](https://rdrr.io/r/stats/glm.html) | 100,000 x 200 | 1.8x | 5x |
| [`qr()`](https://rdrr.io/r/base/qr.html) | 100,000 x 1,000 | 3.2x | 17x |
| [`cor()`](https://rdrr.io/r/stats/cor.html) and [`cov()`](https://rdrr.io/r/stats/cor.html) | 10,000 x 500 | 19x | 30x |
| [`dist()`](https://rdrr.io/r/stats/dist.html), euclidean | 3,000 x 500 | 25x | 72x |
| [`scale()`](https://rdrr.io/r/base/scale.html) | 20,000 x 500 | 8x | 7x |
| [`acf()`](https://rdrr.io/r/stats/acf.html) | 100,000 values, 1,000 lags | 29x | 23x |
| [`filter()`](https://rdrr.io/r/stats/filter.html) | 1,000,000 values, 101 terms | 8x | 12x |

The “all cores” figures for
[`dist()`](https://rdrr.io/r/stats/dist.html) and
[`filter()`](https://rdrr.io/r/stats/filter.html) need a build with
OpenMP (here gcc); the default macOS toolchain builds without it, and
there those two run on one thread. The
[benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html)
compare three machines, including two 16-core Linux servers.

## Use it in packages you already have

Other packages call [`lm()`](https://rdrr.io/r/stats/lm.html),
[`cor()`](https://rdrr.io/r/stats/cor.html) and
[`dist()`](https://rdrr.io/r/stats/dist.html) themselves, and you cannot
edit them. One call switches them all for the session:

``` r

blockqr::blockqr_enable()    # lm(), glm(), qr(), cor(), dist(), ... now run blockqr
blockqr::blockqr_disable()   # back to base R
```

Put the first line in your `.Rprofile` to have it on in every session.
[Get
started](https://ian-flores.github.io/blockqr/articles/blockqr.html#everywhere-at-once-blockqr_enable)
shows how to check that a call went through `blockqr`, and what is not
covered.

`blockqr` is not on CRAN.
[`blockqr_enable()`](https://ian-flores.github.io/blockqr/reference/blockqr_enable.md)
changes functions inside the `stats` and `base` namespaces, which CRAN’s
policies do not allow (`R CMD check` notes its
[`unlockBinding()`](https://rdrr.io/r/base/bindenv.html) call). A CRAN
release would need
[`blockqr_enable()`](https://ian-flores.github.io/blockqr/reference/blockqr_enable.md)
moved to a companion package.

## Where it helps

| your problem | use | worked example |
|----|----|----|
| Regression with many-level factors, splines or interactions: a few hundred model-matrix columns, tens of thousands of rows | [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md), [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md) | [example](https://ian-flores.github.io/blockqr/articles/large-model.html) |
| Correlating many variables, with or without missing values | [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md) | [example](https://ian-flores.github.io/blockqr/articles/ex-correlation.html) |
| Clustering or nearest neighbors on a few thousand observations or more | [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) | [example](https://ian-flores.github.io/blockqr/articles/ex-clustering.html) |
| Standardizing a large matrix, autocorrelation at many lags, wide moving averages | [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md), [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md), [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md) | [get started](https://ian-flores.github.io/blockqr/articles/blockqr.html) |

It does not help with small data, with models that have many rows but
only a handful of columns, or with many small models fitted in a loop.
In those cases `blockqr` passes the work to base R, so nothing is lost.

The QR and model fits
([`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md),
[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md),
[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md))
also need an optimized BLAS such as OpenBLAS, MKL or Apple’s Accelerate.
With R’s default reference BLAS (on Windows, and in CRAN’s macOS build)
they stay at base R’s speed, while the other functions keep their
speedups. The [OpenBLAS and
OpenMP](https://ian-flores.github.io/blockqr/articles/blas-openmp.html)
guide shows how to check which BLAS you have and how to switch.

## Learn more

- [Get
  started](https://ian-flores.github.io/blockqr/articles/blockqr.html):
  every function on a small example
- [OpenBLAS and
  OpenMP](https://ian-flores.github.io/blockqr/articles/blas-openmp.html):
  how to check what you have and what each one buys you
- [Compatibility](https://ian-flores.github.io/blockqr/articles/compatibility.html):
  what “same results” means, the known differences, and how it is
  checked
- [How it
  works](https://ian-flores.github.io/blockqr/articles/internals.html):
  the algorithms, and why other fast packages are not drop-ins

License: GPL (\>= 2). The argument handling of each drop-in is adapted
from R’s `stats` and `base` packages.
