# Getting started with blockqr

`blockqr` speeds up base R routines without changing their results: the
QR decomposition behind [`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html), and
[`cor()`](https://rdrr.io/r/stats/cor.html),
[`cov()`](https://rdrr.io/r/stats/cor.html),
[`var()`](https://rdrr.io/r/stats/cor.html),
[`dist()`](https://rdrr.io/r/stats/dist.html),
[`scale()`](https://rdrr.io/r/base/scale.html),
[`acf()`](https://rdrr.io/r/stats/acf.html) and
[`filter()`](https://rdrr.io/r/stats/filter.html). This vignette shows
how to use each one. The examples are deliberately small so that they
run quickly; several force the fast code with `path = "blocked"`,
because on data this small the default (`path = "auto"`) just hands the
work to base R.

``` r

library(blockqr)
```

## Linear models: `blm()` instead of `lm()`

[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) takes
exactly the same arguments as [`lm()`](https://rdrr.io/r/stats/lm.html)
and returns a genuine `"lm"` object. Here is a model with a deliberately
redundant term: `wt2` is an exact linear combination of `wt` and `hp`.

``` r

d <- transform(mtcars, cyl = factor(cyl), wt2 = 2 * wt - hp)

fit_lm  <- lm(mpg ~ cyl + wt + hp + wt2, data = d)
fit_blm <- blm(mpg ~ cyl + wt + hp + wt2, data = d)

class(fit_blm)
#> [1] "lm"
coef(fit_blm)
#> (Intercept)        cyl6        cyl8          wt          hp         wt2 
#> 35.84599532 -3.35902490 -3.18588444 -3.18140405 -0.02311981          NA
```

The redundant term gets `NA`, exactly as with
[`lm()`](https://rdrr.io/r/stats/lm.html), and the coefficients agree:

``` r

all.equal(coef(fit_lm), coef(fit_blm))
#> [1] TRUE
```

Everything that works on an [`lm()`](https://rdrr.io/r/stats/lm.html)
fit works on a
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) fit,
because it is the same kind of object:

``` r

all.equal(anova(fit_lm), anova(fit_blm))
#> [1] TRUE
all.equal(summary(fit_lm)$coefficients, summary(fit_blm)$coefficients)
#> [1] TRUE
predict(fit_blm, newdata = d[1:3, ], interval = "confidence")
#>                    fit      lwr      upr
#> Mazda RX4     21.60851 19.55833 23.65869
#> Mazda RX4 Wag 20.79725 18.84887 22.74564
#> Datsun 710    26.31500 24.78341 27.84658
```

## Generalized linear models: a `glm()` method

[`glm()`](https://rdrr.io/r/stats/glm.html) lets you choose the fitting
function through its `method` argument, so no separate function is
needed. Pass the name `"bqr_glm.fit"`:

``` r

g_base <- glm(am ~ wt + hp, family = binomial, data = mtcars)
g_bqr  <- glm(am ~ wt + hp, family = binomial, data = mtcars,
              method = "bqr_glm.fit")

all.equal(coef(g_base), coef(g_bqr))
#> [1] TRUE
c(base = g_base$iter, blockqr = g_bqr$iter)
#>    base blockqr 
#>       8       8
```

Passing the name rather than the function itself keeps `g_bqr$method`
short, as it is for an ordinary
[`glm()`](https://rdrr.io/r/stats/glm.html) fit.

## The QR decomposition itself: `bqr()` instead of `qr()`

[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md) returns
a standard `"qr"` object, so base R’s helpers work on it:

``` r

set.seed(1)
design   <- cbind(1, matrix(rnorm(500 * 80), 500))   # 500 rows, 81 columns
response <- rnorm(500)

design_qr <- bqr(design, path = "blocked")   # force the blocked algorithm
design_qr$rank
#> [1] 81
identical(design_qr$pivot, qr(design)$pivot)
#> [1] TRUE
all.equal(qr.coef(design_qr, response), qr.coef(qr(design), response))
#> [1] TRUE
```

## Correlation and covariance: `bcor()`, `bcov()`, `bvar()`

Same arguments as [`cor()`](https://rdrr.io/r/stats/cor.html),
[`cov()`](https://rdrr.io/r/stats/cor.html) and
[`var()`](https://rdrr.io/r/stats/cor.html), including every `use =`
option:

``` r

set.seed(2)
# 300 observations of 20 variables, with 100 values missing at random
survey <- matrix(rnorm(300 * 20), 300, 20)
survey[sample(length(survey), 100)] <- NA

all.equal(bcor(survey, use = "pairwise.complete.obs", path = "blocked"),
          cor(survey, use = "pairwise.complete.obs"))
#> [1] TRUE
all.equal(bcov(survey, use = "complete.obs", path = "blocked"),
          cov(survey, use = "complete.obs"))
#> [1] TRUE
all.equal(bcor(survey[, 1:5], method = "spearman", use = "complete.obs",
               path = "blocked"),
          cor(survey[, 1:5], method = "spearman", use = "complete.obs"))
#> [1] TRUE
```

Rank correlations are where the gains are largest. Base R’s Kendall
correlation compares every pair of observations, so its cost grows with
the square of the number of rows;
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) sorts
instead, and gets exactly the same answer:

``` r

scores <- matrix(rnorm(2000 * 4), 2000, 4)
c(base = system.time(k_base <- cor(scores, method = "kendall"))[["elapsed"]],
  blockqr = system.time(k_fast <- bcor(scores, method = "kendall"))[["elapsed"]])
#>    base blockqr 
#>   0.428   0.002
identical(k_base, k_fast)
#> [1] TRUE
```

## Distances: `bdist()`

Returns the same `"dist"` object as
[`dist()`](https://rdrr.io/r/stats/dist.html), for all six methods. The
`call` attribute records the call to
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md), so
compare the values:

``` r

points <- matrix(rnorm(200 * 30), 200, 30)        # 200 points in 30 dimensions
all.equal(as.numeric(bdist(points, threads = 2, path = "blocked")),
          as.numeric(dist(points)))
#> [1] TRUE

# presence/absence of 30 features at 200 sites
presence <- matrix(rbinom(200 * 30, 1, 0.3), 200, 30)
identical(as.numeric(bdist(presence, "binary", threads = 2, path = "blocked")),
          as.numeric(dist(presence, "binary")))
#> [1] TRUE
```

`threads` only has an effect when the package was built with OpenMP
(standard on Linux and Windows). Euclidean distances also use your BLAS,
which may be multithreaded.

## Centering and scaling: `bscale()`

Bit-for-bit the same as [`scale()`](https://rdrr.io/r/base/scale.html),
attributes included:

``` r

identical(bscale(points, path = "blocked"), scale(points))
#> [1] TRUE
identical(bscale(points, center = FALSE, path = "blocked"),
          scale(points, center = FALSE))
#> [1] TRUE
```

## Time series: `bacf()` and `bfilter()`

[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
computes all lags at once with fast Fourier transforms, so it pays off
for long series and many lags.
[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
replaces `filter(method = "convolution")`:

``` r

series <- arima.sim(list(ar = 0.7), 2000)
series_acf <- bacf(series, lag.max = 300, plot = FALSE, path = "blocked")
all.equal(series_acf$acf, acf(series, lag.max = 300, plot = FALSE)$acf)
#> [1] TRUE

moving_average <- rep(1 / 25, 25)                 # 25-term moving average
all.equal(bfilter(series, moving_average, threads = 2, path = "blocked"),
          stats::filter(series, moving_average))
#> [1] TRUE
```

## Everywhere at once: `blockqr_enable()`

The functions above replace calls in your own code. Packages you use
call [`lm()`](https://rdrr.io/r/stats/lm.html),
[`cor()`](https://rdrr.io/r/stats/cor.html) and
[`dist()`](https://rdrr.io/r/stats/dist.html) themselves, and you cannot
edit them.
[`blockqr_enable()`](https://ian-flores.github.io/blockqr/reference/blockqr_enable.md)
switches base R’s functions to `blockqr`’s for the rest of the session,
for your code and for every package:

``` r

set.seed(1)
height <- rnorm(1e5)
weight <- height + rnorm(1e5)

blockqr_enable()
#> blockqr is on for: lm, lm.fit, lm.wfit, glm.fit, qr, cor, cov, var, dist, scale, acf, filter. Turn it off with blockqr_disable().
```

To check that a call went through `blockqr`, set
`options(blockqr.verbose = TRUE)`: each function then says which code it
ran. [`cor.test()`](https://rdrr.io/r/stats/cor.test.html) is base R’s
own function and calls [`cor()`](https://rdrr.io/r/stats/cor.html)
inside:

``` r

options(blockqr.verbose = TRUE)
test <- cor.test(height, weight)       # cor() inside runs bcor()
#> bcor: blocked kernel (BLAS cross products)
small <- cor(height[1:50], weight[1:50])   # small input: handed to base R
#> bcor: base R (stats::cor)
options(blockqr.verbose = FALSE)
```

A line ending in `base R (...)` means the input was below the cutoff, so
base R did the work, exactly as before.
[`blockqr_disable()`](https://ian-flores.github.io/blockqr/reference/blockqr_enable.md)
puts the original functions back:

``` r

blockqr_disable()
blockqr_enabled()
#> [1] FALSE
```

To have it on in every session, add this line to your `.Rprofile`
(`usethis::edit_r_profile()` opens it):

``` r

if (requireNamespace("blockqr", quietly = TRUE)) blockqr::blockqr_enable(quiet = TRUE)
```

Two things are not switched:

- A copy of a function that was saved before
  [`blockqr_enable()`](https://ian-flores.github.io/blockqr/reference/blockqr_enable.md)
  ran, such as `my_cor <- stats::cor`. The copy is still base R’s
  function. Packages that import a function by name are not in this
  group:
  [`blockqr_enable()`](https://ian-flores.github.io/blockqr/reference/blockqr_enable.md)
  updates those, whether the package was loaded before or after.
- Compiled code that calls R’s C routines directly, without going
  through the R function.

## When the blocked algorithm is used

The blocked algorithm only pays off on large problems. By default
(`path = "auto"`) `blockqr` uses it when the model matrix has at least
64 columns and `n * p^2` is at least `2e8`, and otherwise calls base R.
On Linux with a multithreaded BLAS, which speeds up base R on very tall
matrices, it also needs at least 300 columns or at most 300 rows per
column; on macOS the limit is 10,000 rows per column.
[`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)
tells you which way a problem of a given size will go:

``` r

bqr_use_blocked(n = 1000, p = 10)       # small: base R
#> [1] FALSE
bqr_use_blocked(n = 100000, p = 500)    # large: blocked
#> [1] TRUE
```

You can force one route with `path = "blocked"` or `path = "base"`, or
for a whole session with `options(blockqr.path = "blocked")`. The other
functions have their own cutoffs, each described on its help page: for
example
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) uses
its kernel once `nrow(x) * ncol(x) * ncol(y)` reaches `1e5`, and
[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) uses
the FFT from 128 lags.

## Getting the most out of it

`blockqr` is fastest with an optimized BLAS (OpenBLAS, MKL or Apple
Accelerate) rather than the reference BLAS that some R builds ship with.
The QR and model fits need one: with the reference BLAS, `path = "auto"`
leaves them to base R (see
[`?bqr_use_blocked`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)),
while the correlation, distance and other functions stay fast. You can
check which one your R uses:

``` r

sessionInfo()$BLAS
#> [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"
```

On a large model you can expect roughly 2x faster fits on one core, and
more with a multithreaded BLAS; correlations and distances gain much
more (10-30x is typical). The
[benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html)
have the details, and the [larger
example](https://ian-flores.github.io/blockqr/articles/large-model.html)
walks through a realistic model.

## On this page
