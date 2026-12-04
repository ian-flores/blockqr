# Example: bootstrapping a large regression

A health services researcher models hospital length of stay with a fixed
effect for each of a few hundred hospitals, and wants bootstrap standard
errors because the residuals are far from normal. Every bootstrap
replicate refits the full model to a resampled data set, so any time
saved on one fit is saved again on every replicate. This example runs
the same bootstrap with
[`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html) and with
[`bqr_lm_fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm_fit.md)
and checks that the results are the same.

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

Simulated stays of 20,000 patients in 300 hospitals: a hospital effect,
a smooth age effect, admission type, a severity score and skewed
(log-normal) noise.

``` r

set.seed(2024)
n <- 20000
make_stays <- function(n, n_hosp) {
    hospital_effect <- rnorm(n_hosp, sd = 0.3)
    tibble(
        hospital  = factor(sample(sprintf("h%03d", 1:n_hosp), n, replace = TRUE)),
        age       = runif(n, 18, 95),
        admission = factor(sample(c("elective", "urgent", "emergency"), n,
                                  replace = TRUE, prob = c(0.5, 0.3, 0.2))),
        severity  = rpois(n, 3),
        los       = exp(1 + hospital_effect[as.integer(hospital)] +
                        0.01 * (age - 50) + 0.1 * severity +
                        0.3 * (admission == "emergency") + rnorm(n, sd = 0.6))
    )
}
form <- los ~ hospital + ns(age, df = 8) + admission * severity
d <- make_stays(n, 300)
d
#> # A tibble: 20,000 × 5
#>    hospital   age admission severity   los
#>    <fct>    <dbl> <fct>        <int> <dbl>
#>  1 h244      58.2 urgent           2  1.48
#>  2 h135      61.6 urgent           6  9.15
#>  3 h117      48.3 elective         3  7.18
#>  4 h019      38.1 urgent           3  3.55
#>  5 h078      65.4 emergency        5  7.99
#>  6 h298      79.6 emergency        3 10.5 
#>  7 h101      24.0 elective         4  8.14
#>  8 h259      69.1 urgent           4  6.96
#>  9 h250      50.0 elective         4  2.61
#> 10 h123      26.2 urgent           3  2.91
#> # ℹ 19,990 more rows
X <- model.matrix(form, d)
y <- d$los
dim(X)
#> [1] 20000   313
bqr_use_blocked(nrow(X), ncol(X))
#> [1] TRUE
```

With about 310 columns, the automatic rule sends each fit to the blocked
algorithm. The model matrix is built once; each replicate only resamples
its rows, so the time below is almost all QR.

## The bootstrap

A case-resampling bootstrap: draw 20,000 patients with replacement,
refit, keep the coefficients. Both versions use the same resampled rows.
This page uses `B = 20` replicates to keep the build short; a real
analysis would use 1,000 or more, and the time grows in proportion.

``` r

boot_coef <- function(fit_fun, X, y, idx) {
    sapply(idx, function(i) {
        f <- fit_fun(X[i, , drop = FALSE], y[i])
        b <- numeric(ncol(X))
        b[f$pivot] <- f$coefficients
        b[f$pivot[seq_len(ncol(X)) > f$rank]] <- NA
        b
    })
}
B <- 20
set.seed(1)
idx <- replicate(B, sample.int(n, replace = TRUE), simplify = FALSE)

t_base <- ex_time(cb_base <- boot_coef(.lm.fit, X, y, idx), times = 1)
t_fast <- ex_time(cb_fast <- boot_coef(bqr_lm_fit, X, y, idx), times = 1)
c(base = c(t_base), blockqr = c(t_fast), speedup = round(t_base / t_fast, 1))
#>    base blockqr speedup 
#>  11.353   6.625   1.700
```

`boot_coef()` puts the coefficients back in column order, using the
pivot, and marks any column dropped as aliased with `NA`, which is what
`coef(lm())` does.

## Same answers

``` r

all.equal(cb_base, cb_fast)
#> [1] TRUE
se_base <- apply(cb_base, 1, sd)
se_fast <- apply(cb_fast, 1, sd)
all.equal(se_base, se_fast)
#> [1] TRUE
```

The coefficients agree to rounding error, replicate by replicate, and so
do the bootstrap standard errors. Next to the usual model-based standard
errors from [`summary()`](https://rdrr.io/r/base/summary.html) (twenty
replicates give only a rough bootstrap estimate, of course):

``` r

fit <- blm(form, data = d)
keep <- c("severity", "admissionemergency", "admissionurgent:severity")
tibble(term         = keep,
       model_se     = summary(fit)$coefficients[keep, "Std. Error"],
       bootstrap_se = se_fast[match(keep, colnames(X))])
#> # A tibble: 3 × 3
#>   term                     model_se bootstrap_se
#>   <chr>                       <dbl>        <dbl>
#> 1 severity                   0.0246       0.0212
#> 2 admissionemergency         0.158        0.186 
#> 3 admissionurgent:severity   0.0400       0.0390
```

## Larger models gain more

The gain per fit depends mostly on the number of columns. The same
bootstrap with 100, 200 and 300 hospitals (5 replicates each, so this
chunk stays short):

``` r

time_boot <- function(n_hosp) {
    dd <- make_stays(n, n_hosp)
    Xh <- model.matrix(form, dd)
    ih <- idx[1:5]
    tibble(columns = ncol(Xh),
           base    = c(ex_time(boot_coef(.lm.fit, Xh, dd$los, ih), times = 1)),
           fast    = c(ex_time(boot_coef(bqr_lm_fit, Xh, dd$los, ih), times = 1)),
           speedup = round(base / fast, 1))
}
by_size <- rbind(time_boot(100), time_boot(200), time_boot(300))
by_size
#> # A tibble: 3 × 4
#>   columns  base  fast speedup
#>     <int> <dbl> <dbl>   <dbl>
#> 1     113 0.407 0.444     0.9
#> 2     213 1.28  0.863     1.5
#> 3     313 2.60  1.41      1.8
```

``` r

ex_time_chart(tibble(case = paste(by_size$columns, "columns"),
                     base = by_size$base, fast = by_size$fast),
              title = "5 bootstrap refits, 20,000 rows, live run",
              fast_label = "bqr_lm_fit()", base_label = ".lm.fit()")
```

![Paired horizontal bar chart of seconds for five bootstrap refits with
about 110, 210 and 310 model columns, .lm.fit() against bqr_lm_fit().
The gap between the bars widens as the number of columns grows, and each
pair is labelled with its
speedup.](ex-bootstrap_files/figure-html/by-size-1.png)

For the full bootstrap, the saving per replicate is multiplied by `B`.
Scaling the 20-replicate times above to `B = 1,000` (a projection, not a
measurement):

``` r

round(c(base_minutes = c(t_base) * 1000 / B / 60,
        blockqr_minutes = c(t_fast) * 1000 / B / 60), 1)
#>    base_minutes blockqr_minutes 
#>             9.5             5.5
```

## Larger problems (stored results)

The per-fit speedup for one QR fit, from the package benchmarks on a
16-core Intel Xeon (Google Cloud), run on one thread. Each point is the
median of several runs.

``` r

q <- read.csv(system.file("bench", "gcp", "x86", "qr-1.csv",
                          package = "blockqr"))
q <- q[q$design == "random" & q$n >= 1e4, ]
base_q <- q[q$method == "qr_dqrdc2", ]
fast_q <- q[q$method == "bqr_nb32", ]
m <- merge(base_q, fast_q, by = c("n", "p"))
ex_speedup_chart(
    tibble(x = m$p, speedup = m$median_sec.x / m$median_sec.y,
           group = paste(format(m$n, big.mark = ",", scientific = FALSE),
                         "rows")),
    xlab = "columns (p)",
    title = "Stored: one QR fit, Intel Xeon, 1 thread")
```

![Line chart of the speedup of the blocked QR over base R's QR against
the number of columns (10 to 1,000), one line each for 10,000 and
100,000 rows, from stored benchmarks on one thread of an Intel Xeon.
Below 50 columns the blocked QR is slower (under the dashed 1x line);
from 200 columns up it is 2x to 6x
faster.](ex-bootstrap_files/figure-html/stored-1.png)

Below about 50 columns the blocked QR is slower than base R. The default
`path = "auto"` sends those problems to base R (see
[`?bqr_use_blocked`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)),
so you do not pay for it.

## When it does not help

A bootstrap of a model with a dozen columns refits fast already, and
[`bqr_lm_fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm_fit.md)
passes such fits to [`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html).
Permutation tests and simulations that keep the design matrix fixed and
only change the response do not need refitting at all: compute the QR
once, with [`qr()`](https://rdrr.io/r/base/qr.html) or
[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md), and
apply it to a matrix of responses with
[`qr.coef()`](https://rdrr.io/r/base/qr.html), which base R already does
well. And when most of the time goes into building the model matrix (for
example [`lm()`](https://rdrr.io/r/stats/lm.html) called on a resampled
data frame), that part is not accelerated; build the matrix once and
resample its rows, as above.
