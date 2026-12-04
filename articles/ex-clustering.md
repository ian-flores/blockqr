# Example: clustering and nearest neighbours on many observations

A retailer wants to group a few thousand customers by how they shop, and
to find each customer’s most similar neighbours. Hierarchical
clustering, multidimensional scaling and k nearest neighbours all start
from the same object: the matrix of distances between every pair of
customers, from [`dist()`](https://rdrr.io/r/stats/dist.html). With
thousands of customers that matrix holds millions of distances, and
computing it is the slow step.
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
#> 1 2,000 customers 0.265 0.0250    10.6
#> 2 4,000 customers 1.09  0.0960    11.3
#> 3 6,000 customers 2.43  0.213     11.4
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
much faster than the blockqr bar, and each pair is labelled with the
speedup.](ex-clustering_files/figure-html/timing-chart-1.png)

## Use the distances

The `"dist"` object goes straight into the usual functions. Here are the
three common uses, on 4,000 customers.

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

Classical multidimensional scaling places the customers on a map. Its
own eigen decomposition is slow for thousands of points, so this uses
the first 1,500 customers. A `"dist"` object can be subset by converting
to a matrix and back:

``` r

sub <- 1:1500
map <- cmdscale(as.dist(as.matrix(d)[sub, sub]), k = 2)
seg_cols <- c(ex_pal$fast, ex_pal$accent, ex_pal$gold, ex_pal$muted,
              "#4f7a3a", "#7a4f8a")
op <- par(bg = ex_pal$bg, col.axis = ex_pal$muted, fg = ex_pal$muted,
          las = 1, mar = c(4, 4, 1, 1), cex.axis = 0.85)
plot(map, pch = 16, cex = 0.6, col = seg_cols[segment[sub]],
     xlab = "MDS 1", ylab = "MDS 2", col.lab = ex_pal$ink)
```

![Scatter plot of the first two multidimensional scaling coordinates of
1,500 customers, coloured by their true segment. Most segments form
separate groups; three overlap in the middle of the
map.](ex-clustering_files/figure-html/mds-1.png)

``` r

par(op)
```

k nearest neighbours: for each customer, the 10 closest other customers.
Predicting a customer’s segment from the majority segment of its
neighbours is almost always right:

``` r

dm <- as.matrix(d)
diag(dm) <- Inf
nn <- t(apply(dm, 1, function(r) order(r)[1:10]))
predicted <- apply(nn, 1, function(i) which.max(tabulate(segment[i], 6)))
mean(predicted == segment)
#> [1] 1
```

## Other distance measures

The euclidean case uses fast matrix products. The other methods use a
cache-tiled kernel, which still helps. Manhattan distances on the same
4,000 customers:

``` r

t_base <- ex_time(dist(x, "manhattan"), times = 1)
t_fast <- ex_time(bdist(x, "manhattan"), times = 3)
c(base = t_base, blockqr = t_fast, speedup = round(t_base / t_fast, 1))
#>    base blockqr speedup 
#>   0.835   0.097   8.600
all.equal(as.numeric(attr(t_base, "value")), as.numeric(attr(t_fast, "value")))
#> [1] TRUE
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
#>   1.263   0.376   3.400
all.equal(as.numeric(attr(t_base, "value")), as.numeric(attr(t_fast, "value")))
#> [1] TRUE
na_speedup <- t_base / t_fast
```

On this build, that was 3.4x. If you would fill in missing values before
clustering anyway (with the column mean, say), do that first and you get
the full speed of the complete-data path:

``` r

x_filled <- x_na
col_means <- colMeans(x_filled, na.rm = TRUE)
x_filled[is.na(x_filled)] <- col_means[col(x_filled)[is.na(x_filled)]]
t_base <- ex_time(dist(x_filled), times = 1)
t_fast <- ex_time(bdist(x_filled), times = 3)
c(base = t_base, blockqr = t_fast, speedup = round(t_base / t_fast, 1))
#>    base blockqr speedup 
#>   1.107   0.095  11.700
```

## Larger problems, stored results

Bigger cases take too long to run while the site builds. These numbers
come from the stored benchmarks in the package, run on a 16-core ARM
server (Google Cloud, Neoverse-V2, OpenMP build), for 3,000 observations
with growing numbers of features:

``` r

dir <- system.file("bench", "gcp", "arm", package = "blockqr")
one <- read.csv(file.path(dir, "dist-1.csv"))
all <- read.csv(file.path(dir, "dist-16.csv"))
# bdist() uses the BLAS (Gram) path with one thread, and with 16 threads
# on this machine from 300 columns; otherwise the tiled direct kernel.
pick <- function(d, label, gram_min) {
    d <- d[d$method == "euclidean" & d$n == 3000, ]
    fast <- ifelse(d$p >= gram_min, d$gram_sec, d$direct_sec)
    tibble(x = d$p, speedup = d$base_sec / fast, group = label)
}
ex_speedup_chart(rbind(pick(one, "1 thread", 2), pick(all, "16 threads", 300)),
                 xlab = "features (columns)",
                 title = "Stored results: euclidean dist(), 3,000 rows, ARM server")
```

![Line chart of bdist()'s speedup over dist() for 3,000 observations
against the number of features, on log scales, from a 16-core ARM
server. With one thread the speedup rises from about 1x at 2 features to
about 14x at 500. With 16 threads it is about 1x at 2 features, about
20x at 100 and about 50x at
500.](ex-clustering_files/figure-html/stored-1.png)

The gain grows with the number of features. On the same servers a
[`dist()`](https://rdrr.io/r/stats/dist.html) of 70,000 rows (2.4
billion distances, a 20 GB result) took about a minute in base R and a
few seconds with
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md).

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
