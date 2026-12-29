# Example: clustering and nearest neighbors on many observations

A retailer wants to group a few thousand customers by how they shop, and
to find each customer’s most similar neighbors. Hierarchical clustering,
multidimensional scaling and k nearest neighbors all start from the same
object: the matrix of distances between every pair of customers, from
[`dist()`](https://rdrr.io/r/stats/dist.html). With thousands of
customers that matrix holds millions of distances, and computing it is
the slow step.
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
returns the same `"dist"` object faster.

The timings below were produced when this site was built, on a GitHub
Actions runner (a small virtual machine), so treat them as illustrative.
On your own machine, especially with an optimized multithreaded BLAS,
the gap is usually larger.
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
spreads its work over several threads only when the package was built
with OpenMP. The default macOS toolchain builds without it, so there it
runs on one thread.

``` r

library(blockqr)
library(tibble)
source("_example-helpers.R")
omp <- .Call(blockqr:::C_has_openmp)
c(OpenMP = omp, cores = parallel::detectCores())
#> OpenMP  cores 
#>      1      4
sessionInfo()$BLAS
#> [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"
```

## The data

Simulated shopping profiles: 100 standardized features per customer
(spend per category, visit frequency, basket size and so on), with six
customer segments that differ in their average profile.

``` r

set.seed(11)
n_features <- 100
segment_means <- matrix(rnorm(6 * n_features, sd = 0.6), 6, n_features)
customers <- function(n) {
    segment <- sample(6, n, replace = TRUE)
    x <- segment_means[segment, ] + matrix(rnorm(n * n_features), n, n_features)
    structure(x, segment = segment)
}
```

## Distances at growing size

The number of distances grows with the square of the number of
customers, so doubling the customers makes
[`dist()`](https://rdrr.io/r/stats/dist.html) about four times slower.
Each size is timed once with
[`dist()`](https://rdrr.io/r/stats/dist.html) and three times with
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md),
and the two results are compared:

``` r

sizes <- c(2000, 4000, 6000)
runs <- lapply(sizes, function(n) {
    x <- customers(n)
    t_base <- ex_time(dist(x), times = 1)
    t_fast <- ex_time(bdist(x), times = 3)
    stopifnot(isTRUE(all.equal(as.numeric(attr(t_base, "value")),
                               as.numeric(attr(t_fast, "value")))))
    tibble(case    = sprintf("%s customers", format(n, big.mark = ",")),
           base    = as.numeric(t_base),
           fast    = as.numeric(t_fast),
           speedup = round(base / fast, 1))
})
timing <- do.call(rbind, runs)
timing
#> # A tibble: 3 × 4
#>   case             base   fast speedup
#>   <chr>           <dbl>  <dbl>   <dbl>
#> 1 2,000 customers 0.335 0.0320    10.5
#> 2 4,000 customers 1.33  0.158      8.4
#> 3 6,000 customers 3.00  0.261     11.5
```

Every size matches [`dist()`](https://rdrr.io/r/stats/dist.html) to
rounding error (the
[`stopifnot()`](https://rdrr.io/r/base/stopifnot.html) above would stop
the build otherwise).

``` r

ex_time_chart(timing, title = "Euclidean distances, 100 features",
              base_label = "dist()", fast_label = "bdist()")
```

![Paired horizontal bars of seconds taken by dist() and bdist() for
2,000, 4,000 and 6,000 customers with 100 features. The base R bar grows
much faster than the blockqr bar, and each pair is labeled with the
speedup.](ex-clustering_files/figure-html/timing-chart-1.png)

## Use the distances

The `"dist"` object goes straight into the usual functions. Here are two
common uses, on 4,000 customers.

``` r

x <- customers(4000)
segment <- attr(x, "segment")
d <- bdist(x)
```

Hierarchical clustering recovers the six segments:

``` r

tree <- hclust(d, method = "ward.D2")
table(cluster = cutree(tree, k = 6), segment = segment)
#>        segment
#> cluster   1   2   3   4   5   6
#>       1   0   0   1   1   1 676
#>       2   0 654   0   0   1   0
#>       3   0   0 675   0   0   0
#>       4   0   5   0   0 665   0
#>       5 682   0   0   0   0   0
#>       6   0   1   0 636   0   2
```

k nearest neighbors: for each customer, the 10 closest other customers.
Predicting a customer’s segment from the majority segment of its
neighbors is almost always right:

``` r

dm <- as.matrix(d)
diag(dm) <- Inf
nn <- t(apply(dm, 1, function(r) order(r)[1:10]))
predicted <- apply(nn, 1, function(i) which.max(tabulate(segment[i], 6)))
mean(predicted == segment)
#> [1] 1
```

## Missing values

Real profiles have gaps. Here 1% of the values are missing.
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
handles them exactly as [`dist()`](https://rdrr.io/r/stats/dist.html)
does: each pair uses the features present in both customers, and the sum
is scaled up to all features. It still uses matrix products, now also of
the pattern of missing values, which takes about four times the
arithmetic. So the gain is smaller than on complete data, and it depends
more on the machine: with 100 features, as here, it ranges from slower
than [`dist()`](https://rdrr.io/r/stats/dist.html) to several times
faster, and it grows with the number of features:

``` r

x_na <- customers(4000)
x_na[sample(length(x_na), length(x_na) %/% 100)] <- NA
t_base <- ex_time(dist(x_na), times = 1)
t_fast <- ex_time(bdist(x_na), times = 3)
c(base = t_base, blockqr = t_fast, speedup = round(t_base / t_fast, 1))
#>    base blockqr speedup 
#>   1.541   0.519   3.000
all.equal(as.numeric(attr(t_base, "value")), as.numeric(attr(t_fast, "value")))
#> [1] TRUE
na_speedup <- t_base / t_fast
```

On this build, that was 3.0x. If you would fill in missing values before
clustering anyway (with the column mean, say), do that first and you get
the full speed of the complete-data path.

## When it does not help

- **Few observations.** Below about a million units of work (rows
  squared times columns)
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  simply calls [`dist()`](https://rdrr.io/r/stats/dist.html).
- **Very few features.** With two or three columns there is little
  arithmetic per pair to save; most of the time is writing the result.
- **Missing values with fewer than a few hundred features,** as shown
  above. Fill them in first if your analysis allows it.
- **The distance step is not the bottleneck.**
  [`hclust()`](https://rdrr.io/r/stats/hclust.html) and especially
  [`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html) have their own
  cost, which `blockqr` does not change. And the result itself needs
  `8 * n^2 / 2` bytes: 1.6 GB for 20,000 observations, whichever
  function computes it.

## On this page
