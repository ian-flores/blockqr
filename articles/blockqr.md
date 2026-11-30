# Getting started with blockqr

`blockqr` speeds up the QR decomposition behind
[`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html) without changing any
results. This vignette shows how to use it. The examples are
deliberately small so that they run quickly. On data this small
`blockqr` just hands the work to base R, and the speed-up only appears
on large models (see the last section).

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
X <- cbind(1, matrix(rnorm(500 * 80), 500))
y <- rnorm(500)

q <- bqr(X, path = "blocked")   # force the blocked algorithm
q$rank
#> [1] 81
identical(q$pivot, qr(X)$pivot)
#> [1] TRUE
all.equal(qr.coef(q, y), qr.coef(qr(X), y))
#> [1] TRUE
```

## When the blocked algorithm is used

The blocked algorithm only pays off on large problems. By default
(`path = "auto"`) `blockqr` uses it when the model matrix has at least
64 columns and `n * p^2` is at least `2e8`, and otherwise calls base R.
[`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)
tells you which way a problem of a given size will go:

``` r

bqr_use_blocked(n = 1000, p = 10)       # small: base R
#> [1] FALSE
bqr_use_blocked(n = 100000, p = 200)    # large: blocked
#> [1] TRUE
```

You can force one route with `path = "blocked"` or `path = "base"`, or
for a whole session with `options(blockqr.path = "blocked")`.

## Getting the most out of it

`blockqr` is fastest with an optimized BLAS (OpenBLAS, MKL or Apple
Accelerate) rather than the reference BLAS that some R builds ship with.
You can check which one your R uses:

``` r

sessionInfo()$BLAS
```

On a large model you can expect roughly 2x faster fits on one core, and
more with a multithreaded BLAS. The
[benchmarks](https://ian-flores.github.io/blockqr/articles/benchmarks.html)
have the details, and the [larger
example](https://ian-flores.github.io/blockqr/articles/large-model.html)
walks through a realistic model.
