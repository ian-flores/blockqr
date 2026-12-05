# Example: standardizing a large matrix before PCA

An analyst has 100 measurements on a few hundred thousand households and
wants their principal components. The variables are on different scales,
so each column is first centered and divided by its standard deviation,
with [`scale()`](https://rdrr.io/r/base/scale.html) or with
`prcomp(scale. = TRUE)`, which calls
[`scale()`](https://rdrr.io/r/base/scale.html). On tens of millions of
cells [`scale()`](https://rdrr.io/r/base/scale.html) is slow, because it
builds several temporary copies of the matrix.
[`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
does each column in one pass and returns exactly the same result, bit
for bit.

The timings below were produced when this site was built, on a GitHub
Actions runner (a small virtual machine), so treat them as illustrative.
[`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
does not use threads, so OpenMP makes no difference here.

``` r

library(blockqr)
library(tibble)
source("_example-helpers.R")
```

## The data

Simulated household measurements: 100 columns on very different scales
(incomes in the tens of thousands, counts, proportions), driven by a few
underlying factors, with 0.5% of the values missing.

``` r

set.seed(3)
households <- function(n, p = 100) {
    factors <- matrix(rnorm(n * 4), n, 4)
    loadings <- matrix(rnorm(4 * p), 4, p)
    x <- factors %*% loadings + matrix(rnorm(n * p), n, p)
    x <- sweep(x, 2, 10^runif(p, -1, 4), "*")
    x[sample(length(x), length(x) %/% 200)] <- NA
    x
}
```

## Standardizing at growing size

Each size is timed once with
[`scale()`](https://rdrr.io/r/base/scale.html) and three times with
[`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md),
and the results are compared with
[`identical()`](https://rdrr.io/r/base/identical.html), which allows no
difference at all:

``` r

sizes <- c(100000, 200000, 400000)
runs <- lapply(sizes, function(n) {
    x <- households(n)
    t_base <- ex_time(scale(x), times = 1)
    t_fast <- ex_time(bscale(x), times = 3)
    same <- identical(attr(t_base, "value"), attr(t_fast, "value"))
    tibble(case      = sprintf("%s x 100", format(n, big.mark = ",", scientific = FALSE)),
           base      = as.numeric(t_base),
           fast      = as.numeric(t_fast),
           speedup   = round(base / fast, 1),
           identical = same)
})
timing <- do.call(rbind, runs)
timing
#> # A tibble: 3 × 5
#>   case           base   fast speedup identical
#>   <chr>         <dbl>  <dbl>   <dbl> <lgl>    
#> 1 100,000 x 100  0.49 0.0710     6.9 TRUE     
#> 2 200,000 x 100  1.06 0.141      7.5 TRUE     
#> 3 400,000 x 100  2.01 0.279      7.2 TRUE
```

``` r

ex_time_chart(timing[, c("case", "base", "fast")],
              title = "Centering and scaling 100 columns",
              base_label = "scale()", fast_label = "bscale()")
```

![Paired horizontal bars of seconds taken by scale() and bscale() on
matrices of 100,000, 200,000 and 400,000 rows by 100 columns. The
scale() bars are several times longer than the bscale() bars at every
size, and each pair is labeled with the
speedup.](ex-scale_files/figure-html/timing-chart-1.png)

The missing values are handled exactly as
[`scale()`](https://rdrr.io/r/base/scale.html) handles them: means and
standard deviations use the non-missing values, and missing values stay
missing.

## Then the principal components

`prcomp(x, scale. = TRUE)` standardizes with
[`scale()`](https://rdrr.io/r/base/scale.html) internally. Doing the
standardization with
[`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
first and then calling `prcomp(center = FALSE)` (the data are already
centered) gives the identical result, including the stored centers and
scales. Missing values must be removed before PCA; here incomplete rows
are dropped.

``` r

x <- households(400000)
x <- x[complete.cases(x), ]
dim(x)
#> [1] 242297    100
t_base <- ex_time(prcomp(x, scale. = TRUE), times = 1)
t_fast <- ex_time(prcomp(bscale(x), center = FALSE), times = 1)
pca_base <- attr(t_base, "value")
pca_fast <- attr(t_fast, "value")
c(base = t_base, blockqr = t_fast, speedup = round(t_base / t_fast, 2))
#>    base blockqr speedup 
#>   2.940   2.081   1.410
parts <- c("sdev", "rotation", "center", "scale", "x")
identical(pca_base[parts], pca_fast[parts])
#> [1] TRUE
round(pca_fast$sdev[1:6], 2)
#> [1] 4.64 4.57 3.95 3.83 0.86 0.83
```

The first four components carry the four simulated factors. The gain for
the whole PCA is smaller than for
[`scale()`](https://rdrr.io/r/base/scale.html) alone, because the
singular value decomposition inside
[`prcomp()`](https://rdrr.io/r/stats/prcomp.html) takes most of the time
and `blockqr` does not change it.

## Stored results on other machines

How much
[`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
gains depends on the machine, mostly on memory speed. These numbers come
from the stored benchmarks in the package, all on one thread: a MacBook
Pro (Apple silicon) and two 16-core Google Cloud servers, ARM
(Neoverse-V2) and x86 (Xeon), standardizing a 20,000 by 500 matrix.

``` r

bench_dir <- system.file("bench", package = "blockqr")
read_scale <- function(file, label) {
    d <- read.csv(file.path(bench_dir, file))
    d <- d[d$kernel == "scale" & d$size == "20000x500", ]
    tibble(case = label, base = d$base_sec, fast = d$new_sec)
}
stored <- rbind(read_scale("gcp/arm/misc-1.csv", "ARM server"),
                read_scale("gcp/x86/misc-1.csv", "x86 server"),
                read_scale("misc-noomp-1.csv", "Mac"))
ex_time_chart(stored, title = "Stored results, 20,000 x 500, one thread",
              base_label = "scale()", fast_label = "bscale()")
```

![Paired horizontal bars of seconds taken by scale() and bscale() on a
20,000 by 500 matrix on three machines, one thread. The speedup is about
8x on the Mac, about 4x on the x86 server and about 1.8x on the ARM
server.](ex-scale_files/figure-html/stored-1.png)

## When it does not help

- **Small matrices.** Below 10,000 cells
  [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
  calls [`scale()`](https://rdrr.io/r/base/scale.html); the time is
  negligible either way.
- **When something else dominates.** As the PCA above shows, the
  standardization is often a small part of the whole analysis. If
  [`scale()`](https://rdrr.io/r/base/scale.html) takes a fraction of a
  second, there is little to win.
- **Some machines gain less.** On the ARM server the gain was under 2x.
- **Non-numeric input.** Complex matrices and other types always go to
  [`scale()`](https://rdrr.io/r/base/scale.html).
