# Example: correlating many variables

A risk analyst needs the correlation matrix of daily returns for a
thousand stocks over twenty years. Some stocks were listed partway
through, so their early history is missing and each pair of stocks has
to use the days on which both traded. This example compares
[`cor()`](https://rdrr.io/r/stats/cor.html) with
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) on
that problem and checks that the answers are the same.

The timings below were produced when this site was built, on a GitHub
Actions runner (a small virtual machine), so treat them as illustrative.
On your own machine, especially with an optimized multithreaded BLAS,
the gap is usually larger.

``` r

library(blockqr)
library(tibble)
sessionInfo()$BLAS
#> [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"
```

## The data

Simulated daily returns of 1,000 stocks over 5,000 trading days (about
twenty years). Each return is a market move, a move shared by the
stock’s sector (one of ten), and noise.

``` r

set.seed(11)
n_days   <- 5000
n_stocks <- 1000
market   <- rnorm(n_days, sd = 0.010)                    # one move per day
sectors  <- matrix(rnorm(n_days * 10, sd = 0.008), n_days, 10)
stocks   <- tibble(ticker = sprintf("stock%04d", seq_len(n_stocks)),
                   sector = rep(1:10, length.out = n_stocks),
                   beta   = runif(n_stocks, 0.6, 1.4))
stocks
#> # A tibble: 1,000 × 3
#>    ticker    sector  beta
#>    <chr>      <int> <dbl>
#>  1 stock0001      1 1.34 
#>  2 stock0002      2 1.33 
#>  3 stock0003      3 0.900
#>  4 stock0004      4 0.733
#>  5 stock0005      5 1.39 
#>  6 stock0006      6 1.29 
#>  7 stock0007      7 0.848
#>  8 stock0008      8 0.603
#>  9 stock0009      9 1.11 
#> 10 stock0010     10 0.727
#> # ℹ 990 more rows
returns  <- outer(market, stocks$beta) + sectors[, stocks$sector] +
    matrix(rnorm(n_days * n_stocks, sd = 0.015), n_days, n_stocks)
colnames(returns) <- stocks$ticker
dim(returns)
#> [1] 5000 1000
```

## Complete data

First the full matrix, with no missing values. The live run uses the
first 250, 500 and all 1,000 stocks. Base R is timed once;
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) is
the median of three runs.

``` r

sizes <- c(250, 500, 1000)
complete <- do.call(rbind, lapply(sizes, function(p) {
    x <- returns[, 1:p]
    base <- ex_time(cor(x), times = 1)
    fast <- ex_time(bcor(x))
    stopifnot(isTRUE(all.equal(attr(base, "value"), attr(fast, "value"))))
    tibble(stocks = p, base = c(base), fast = c(fast),
           speedup = round(base / fast, 1))
}))
complete
#> # A tibble: 3 × 4
#>   stocks  base   fast speedup
#>    <dbl> <dbl>  <dbl>   <dbl>
#> 1    250 0.372 0.0150    24.8
#> 2    500 1.48  0.0460    32.2
#> 3   1000 5.94  0.126     47.2
```

Every size gives the same matrix as
[`cor()`](https://rdrr.io/r/stats/cor.html), to rounding error (the
[`stopifnot()`](https://rdrr.io/r/base/stopifnot.html) above would have
stopped the build otherwise). For the full 1,000 stocks:

``` r

r_base <- cor(returns)
r_fast <- bcor(returns)
all.equal(r_base, r_fast)
#> [1] TRUE
max(abs(r_base - r_fast))
#> [1] 3.330669e-16
```

## Stocks listed partway through

Now 30% of the stocks start trading at a random day, so their earlier
returns are `NA`. A few scattered days are also missing (trading halts).
With `use = "pairwise.complete.obs"`, each pair of stocks uses the days
on which both have a return, which is what you want here: dropping every
day with any missing stock would throw away most of the history.

``` r

returns_na <- returns
late <- sample(n_stocks, 0.3 * n_stocks)
for (j in late) returns_na[seq_len(sample(500:4000, 1)), j] <- NA
returns_na[sample(length(returns_na), length(returns_na) %/% 500)] <- NA
mean(is.na(returns_na))
#> [1] 0.1347096
sum(complete.cases(returns_na))
#> [1] 129
```

Only 129 of the 5,000 days have a return for every stock, so
`use = "complete.obs"` would throw away almost all of the data.

``` r

pairwise <- do.call(rbind, lapply(sizes, function(p) {
    x <- returns_na[, 1:p]
    base <- ex_time(cor(x, use = "pairwise.complete.obs"), times = 1)
    fast <- ex_time(bcor(x, use = "pairwise.complete.obs"))
    stopifnot(isTRUE(all.equal(attr(base, "value"), attr(fast, "value"))))
    tibble(stocks = p, base = c(base), fast = c(fast),
           speedup = round(base / fast, 1))
}))
pairwise
#> # A tibble: 3 × 4
#>   stocks   base   fast speedup
#>    <dbl>  <dbl>  <dbl>   <dbl>
#> 1    250  0.704 0.0630    11.2
#> 2    500  2.90  0.201     14.4
#> 3   1000 11.7   0.681     17.2
```

Again the answers agree with [`cor()`](https://rdrr.io/r/stats/cor.html)
at every size. The gain is smaller than on complete data because the
pairwise sums need several matrix products (of the data and of its
pattern of missing values) instead of one, but it is still several times
faster.

## Speedup by size

``` r

ex_speedup_chart(
    rbind(tibble(x = complete$stocks, speedup = complete$base / complete$fast,
                 group = "complete data"),
          tibble(x = pairwise$stocks, speedup = pairwise$base / pairwise$fast,
                 group = "pairwise, with NAs")),
    xlab = "stocks (columns), 5,000 days",
    title = "bcor() vs cor(), live run when this page was built")
```

![Line chart of the speedup of bcor() over cor() against the number of
stocks (250, 500, 1,000), one line for complete data and one for
pairwise-complete data with missing values. Both lines rise with the
number of stocks and stay above the dashed 1x
line.](ex-correlation_files/figure-html/growth-1.png)

``` r

ex_time_chart(tribble(
    ~case,                 ~base,              ~fast,
    "complete data",       complete$base[3],   complete$fast[3],
    "pairwise, with NAs",  pairwise$base[3],   pairwise$fast[3]),
    title = "1,000 stocks x 5,000 days", fast_label = "bcor()",
    base_label = "cor()")
```

![Paired horizontal bar chart of seconds for the 1,000-stock correlation
matrix, base R cor() against bcor(), for complete data and for
pairwise-complete data with missing values. The bcor() bars are much
shorter and each pair is labelled with its
speedup.](ex-correlation_files/figure-html/full-size-1.png)

Base R computes one dot product per pair of columns, so its time grows
with the square of the number of columns.
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) does
the same amount of arithmetic, but as one large matrix product, which
runs far closer to the processor’s peak speed. The speedup at each size
moves around a bit from build to build, since each base R time is a
single run.

## The result is usable straight away

The correlation matrix recovers the ten sectors:

``` r

tree <- hclust(as.dist(1 - r_fast), method = "average")
table(found = cutree(tree, k = 10), sector = stocks$sector)
#>      sector
#> found   1   2   3   4   5   6   7   8   9  10
#>    1  100   0   0   0   0   0   0   0   0   0
#>    2    0 100   0   0   0   0   0   0   0   0
#>    3    0   0 100   0   0   0   0   0   0   0
#>    4    0   0   0 100   0   0   0   0   0   0
#>    5    0   0   0   0 100   0   0   0   0   0
#>    6    0   0   0   0   0 100   0   0   0   0
#>    7    0   0   0   0   0   0 100   0   0   0
#>    8    0   0   0   0   0   0   0 100   0   0
#>    9    0   0   0   0   0   0   0   0 100   0
#>    10   0   0   0   0   0   0   0   0   0 100
```

## Larger problems (stored results)

Sizes that would take minutes in base R are too slow to run while the
site builds. These are stored results from the package benchmarks, run
on a 16-core Intel Xeon (Google Cloud, OpenBLAS, all cores), one run per
case.

``` r

sc <- read.csv(system.file("bench", "gcp", "x86", "scale.csv",
                           package = "blockqr"))
sc <- sc[grepl("cor_", sc$case), ]
labels <- c(cor_1e5_1000  = "100,000 x 1,000",
            cor_1e6_200   = "1,000,000 x 200",
            cor_2e4_5000  = "20,000 x 5,000",
            pcor_1e5_500  = "100,000 x 500, NAs",
            pcor_2e4_2000 = "20,000 x 2,000, NAs")
sc$case <- labels[sc$case]
sc <- sc[order(sc$base_sec), ]
ex_time_chart(tibble(case = sc$case, base = sc$base_sec,
                     fast = sc$blockqr_sec),
              title = "Stored: 16-core Xeon, all cores",
              fast_label = "bcor()", base_label = "cor()")
```

![Paired horizontal bar chart of seconds from stored benchmarks on a
16-core Intel Xeon. Five cases of cor() and pairwise cor() with 200 to
5,000 columns. Base R takes from 33 to 387 seconds; bcor() takes about 1
to 2 seconds in every case, between 14x and 190x
faster.](ex-correlation_files/figure-html/stored-1.png)

The rows marked “NAs” use `use = "pairwise.complete.obs"`. All results
agree with [`cor()`](https://rdrr.io/r/stats/cor.html) to within `3e-16`
(column `err_rel_to_max` in the same file).

## When it does not help

With only a few columns there is little to gain: base R needs one dot
product per pair, and with ten columns that is only 45 dot products.
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) falls
back to [`cor()`](https://rdrr.io/r/stats/cor.html) when the work (rows
times columns squared) is below
`getOption("blockqr.cov_work_min", 1e5)`, so small calls cost nothing
extra. Many rows with very few columns (1,000,000 x 5, say) gain little,
because both versions are then limited by reading the data once. With
pairwise-complete data, any pair whose fast formula would lose precision
(for example a column with a huge mean relative to its spread) is
recomputed with base R’s exact loop, which costs time if many pairs need
it.
