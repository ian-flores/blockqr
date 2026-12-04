# Example: a large regression

This example fits the kind of model where
[`lm()`](https://rdrr.io/r/stats/lm.html) gets slow: many rows, a factor
with hundreds of levels, and a smooth trend. It compares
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
sessionInfo()$BLAS
#> [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"
```

## The data

Simulated daily sales for 300 stores over a year: a store effect, a
smooth seasonal trend, a price effect that differs by weekday, and
noise.

``` r

set.seed(42)
n <- 60000
d <- data.frame(
    store   = factor(sample(sprintf("s%03d", 1:300), n, replace = TRUE)),
    day     = sample(1:365, n, replace = TRUE),
    weekday = factor(sample(c("Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"),
                            n, replace = TRUE)),
    price   = runif(n, 1, 10)
)
store_eff <- rnorm(300, sd = 2)
d$sales <- 50 + store_eff[as.integer(d$store)] +
    5 * sin(2 * pi * d$day / 365) - 1.5 * d$price +
    rnorm(n, sd = 3)

form <- sales ~ store + ns(day, df = 12) + weekday * price
p <- ncol(model.matrix(form, d))
c(rows = n, columns = p)
#>    rows columns 
#>   60000     325
bqr_use_blocked(n, p)
#> [1] TRUE
```

With about 320 columns, the automatic rule sends this model to the
blocked algorithm.

## Fitting

``` r

t_lm  <- system.time(fit_lm  <- lm(form, data = d))[["elapsed"]]
t_blm <- system.time(fit_blm <- blm(form, data = d))[["elapsed"]]
c(lm = t_lm, blm = t_blm, speedup = round(t_lm / t_blm, 2))
#>      lm     blm speedup 
#>   1.462   0.692   2.110
```

Part of the time in both fits is spent building the model matrix, which
`blockqr` does not change. The QR step alone shows the difference more
clearly:

``` r

X <- model.matrix(form, d)
y <- d$sales
t_base <- system.time(f1 <- .lm.fit(X, y))[["elapsed"]]
t_bqr  <- system.time(f2 <- bqr_lm_fit(X, y))[["elapsed"]]
c(base = t_base, blockqr = t_bqr, speedup = round(t_base / t_bqr, 2))
#>    base blockqr speedup 
#>   2.457   0.542   4.530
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
the same because it uses the same pivoting rule:

``` r

promo_store <- rbinom(300, 1, 0.3)
d$promo <- promo_store[as.integer(d$store)]
form2 <- update(form, . ~ . + promo)

c_lm  <- coef(lm(form2, data = d))
c_blm <- coef(blm(form2, data = d))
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
repeats every iteration.

``` r

d$high <- as.integer(d$sales > median(d$sales))
t_glm <- system.time(
    g1 <- glm(high ~ store + ns(day, df = 12) + price, binomial, data = d)
)[["elapsed"]]
t_bqr <- system.time(
    g2 <- glm(high ~ store + ns(day, df = 12) + price, binomial, data = d,
              method = "bqr_glm.fit")
)[["elapsed"]]
c(glm = t_glm, blockqr = t_bqr, speedup = round(t_glm / t_bqr, 2))
#>     glm blockqr speedup 
#>   8.483   4.250   2.000
all.equal(coef(g1), coef(g2))
#> [1] TRUE
c(base = g1$iter, blockqr = g2$iter)
#>    base blockqr 
#>       6       6
```
