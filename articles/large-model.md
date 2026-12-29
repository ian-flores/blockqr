# Example: a large regression

A retail analyst models daily sales with a fixed effect for each of 300
stores, a smooth seasonal trend and a price effect that differs by
weekday. This is the kind of model where
[`lm()`](https://rdrr.io/r/stats/lm.html) gets slow: many rows and a few
hundred model-matrix columns. This example compares
[`lm()`](https://rdrr.io/r/stats/lm.html) with
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) and
checks that the answers are the same.

The timings below were produced when this site was built, on a GitHub
Actions runner (a small virtual machine), so treat them as illustrative.
On your own machine, especially with an optimized multithreaded BLAS,
the gap is usually larger.

``` r

library(blockqr)
library(splines)
library(tibble)
sessionInfo()$BLAS
#> [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"
```

## The data

Simulated daily sales for 300 stores over a year, 100,000 store-days: a
store effect, a smooth seasonal trend, a price effect that differs by
weekday, and noise.

``` r

make_sales <- function(n, n_stores) {
    store_effect <- rnorm(n_stores, sd = 2)
    tibble(
        store   = factor(sample(sprintf("s%03d", 1:n_stores), n, replace = TRUE)),
        day     = sample(1:365, n, replace = TRUE),
        weekday = factor(sample(c("Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"),
                                n, replace = TRUE)),
        price   = runif(n, 1, 10),
        sales   = 50 + store_effect[as.integer(store)] +
                  5 * sin(2 * pi * day / 365) - 1.5 * price + rnorm(n, sd = 3)
    )
}
set.seed(42)
n <- 100000
d <- make_sales(n, 300)
d
#> # A tibble: 100,000 × 5
#>    store   day weekday price sales
#>    <fct> <int> <fct>   <dbl> <dbl>
#>  1 s100    158 Sat      1.83  52.0
#>  2 s198      2 Mon      4.13  43.3
#>  3 s091     64 Fri      1.49  57.8
#>  4 s212     85 Mon      3.54  54.9
#>  5 s281    323 Wed      2.31  40.2
#>  6 s024    346 Sun      7.35  41.0
#>  7 s080    168 Wed      4.27  46.7
#>  8 s016     18 Sat      2.47  53.6
#>  9 s243     12 Wed      5.45  44.7
#> 10 s003    221 Tue      6.61  37.0
#> # ℹ 99,990 more rows

form <- sales ~ store + ns(day, df = 12) + weekday * price
p <- ncol(model.matrix(form, d))
c(rows = n, columns = p)
#>    rows columns 
#>  100000     325
bqr_use_blocked(n, p)
#> [1] TRUE
```

With about 320 columns, the automatic rule sends this model to the
blocked algorithm.

## Fitting

``` r

t_lm  <- ex_time(fit_lm  <- lm(form, data = d), times = 1)
t_blm <- ex_time(fit_blm <- blm(form, data = d), times = 1)
c(lm = c(t_lm), blm = c(t_blm), speedup = round(t_lm / t_blm, 2))
#>      lm     blm speedup 
#>   6.089   1.613   3.770
```

Part of the time in both fits is spent building the model matrix, which
`blockqr` does not change. The QR step alone shows the difference more
clearly:

``` r

X <- model.matrix(form, d)
y <- d$sales
t_base <- ex_time(f1 <- .lm.fit(X, y), times = 1)
t_bqr  <- ex_time(f2 <- bqr_lm_fit(X, y))
c(base = c(t_base), blockqr = c(t_bqr), speedup = round(t_base / t_bqr, 2))
#>    base blockqr speedup 
#>   4.372   1.149   3.810
all.equal(f1$coefficients, f2$coefficients)
#> [1] TRUE
```

## Same answers

``` r

all.equal(coef(fit_lm), coef(fit_blm))
#> [1] TRUE
all.equal(anova(fit_lm), anova(fit_blm))
#> [1] TRUE
all.equal(summary(fit_lm)$sigma, summary(fit_blm)$sigma)
#> [1] TRUE
```

## A rank-deficient version

Real models often contain redundant columns. Here `promo` is defined so
that it is fully determined by the store, so it is aliased with the
store dummies. [`lm()`](https://rdrr.io/r/stats/lm.html) drops it and
reports `NA`, and
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) does
the same because it uses the same pivoting rule. (This check uses the
first 30,000 rows to keep the build short; the pivoting does not depend
on the size.)

``` r

promo_store <- rbinom(300, 1, 0.3)
d$promo <- promo_store[as.integer(d$store)]
form2 <- update(form, . ~ . + promo)
d30 <- d[1:30000, ]

c_lm  <- coef(lm(form2, data = d30))
c_blm <- coef(blm(form2, data = d30))
c_lm[is.na(c_lm)]
#> promo 
#>    NA
identical(is.na(c_lm), is.na(c_blm))
#> [1] TRUE
all.equal(c_lm, c_blm)
#> [1] TRUE
```

## Logistic regression

The same applies to [`glm()`](https://rdrr.io/r/stats/glm.html). Here is
a model for whether a day is a high sales day, fitted by iteratively
reweighted least squares. Each iteration is a weighted QR, so the gain
repeats every iteration. (This fit uses the first 50,000 rows, because
base R needs several QR fits here and the site has a build-time budget.)

``` r

d$high <- as.integer(d$sales > median(d$sales))
d50 <- d[1:50000, ]
t_glm <- ex_time(
    g1 <- glm(high ~ store + ns(day, df = 12) + price, binomial, data = d50),
    times = 1)
t_bglm <- ex_time(
    g2 <- glm(high ~ store + ns(day, df = 12) + price, binomial, data = d50,
              method = "bqr_glm.fit"),
    times = 1)
c(glm = c(t_glm), blockqr = c(t_bglm), speedup = round(t_glm / t_bglm, 2))
#>     glm blockqr speedup 
#>  11.677   4.564   2.560
all.equal(coef(g1), coef(g2))
#> [1] TRUE
c(base = g1$iter, blockqr = g2$iter)
#>    base blockqr 
#>       6       6
```

## Summary

``` r

ex_time_chart(tribble(
    ~case,                          ~base,      ~fast,
    "QR step only",                 c(t_base),  c(t_bqr),
    "lm() vs blm()",                c(t_lm),    c(t_blm),
    "logistic glm(), 50,000 rows",  c(t_glm),   c(t_bglm)),
    title = "300 stores, live run")
```

![Paired horizontal bar chart of seconds for three fits of the 300-store
model: lm() against blm() and the QR step alone on 100,000 rows, and
logistic glm() against glm with method bqr_glm.fit on 50,000 rows.
blockqr is faster in each case, by the most in the QR step; each pair is
labeled with its speedup.](large-model_files/figure-html/summary-1.png)

Here the QR step alone was 3.8x faster and the whole
[`lm()`](https://rdrr.io/r/stats/lm.html) fit 3.8x. `blockqr` speeds up
only the QR step: building the model frame and model matrix (and, for
[`glm()`](https://rdrr.io/r/stats/glm.html), the bookkeeping between
iterations) costs the same either way, so on most machines the
whole-model gain is the smaller of the two. Timings of a single run
vary, so the two can come out the other way round.

## When it does not help

Models with many rows but only a handful of columns (say, 10 numeric
predictors) gain nothing: the blocked QR is slower there, so
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) hands
them to [`lm()`](https://rdrr.io/r/stats/lm.html)’s own code (see
[`?bqr_use_blocked`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md):
the blocked path is used when there are at least 64 columns and rows
times columns squared is at least `2e8`, and, on Linux with a
multithreaded BLAS, at least 300 columns or at most 300 rows per
column). With R’s reference BLAS (the default on Windows) it is never
used, because there it is slower everywhere. When most of the time goes
into [`model.frame()`](https://rdrr.io/r/stats/model.frame.html) and
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html), for
example with many character columns converted to factors on every call,
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) cannot
help with that part.

## On this page
