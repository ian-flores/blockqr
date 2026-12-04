# Example: correlation and clustering on a large matrix

This example works through a common analysis of a wide data matrix:
standardize the variables, correlate them, cluster them, and cluster the
observations by distance. Each step is timed with base R and with
`blockqr`, and the results are checked against each other.

The timings were produced when this site was built, on a GitHub Actions
runner (a small virtual machine), so treat them as illustrative. With an
optimized multithreaded BLAS, or a build with OpenMP, the gap is usually
larger.

``` r

library(blockqr)
sessionInfo()$BLAS
#> [1] "/usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3"
```

## The data

Simulated expression levels of 400 genes in 20,000 cells. Genes come in
eight modules whose members move together, plus noise, and 1% of the
values are missing.

``` r

set.seed(7)
n_cells <- 20000
n_genes <- 400
module  <- rep(1:8, length.out = n_genes)
module_activity <- matrix(rnorm(n_cells * 8), n_cells, 8)
expression <- module_activity[, module] + matrix(rnorm(n_cells * n_genes), n_cells, n_genes)
colnames(expression) <- sprintf("gene%03d", seq_len(n_genes))
expression[sample(length(expression), length(expression) %/% 100)] <- NA
dim(expression)
#> [1] 20000   400
```

A small helper times an expression and returns its value:

``` r

timed <- function(expr) {
    t <- system.time(value <- expr)[["elapsed"]]
    list(value = value, seconds = t)
}
```

## Standardize the genes

``` r

base_scaled  <- timed(scale(expression))
fast_scaled  <- timed(bscale(expression))
c(base = base_scaled$seconds, blockqr = fast_scaled$seconds)
#>    base blockqr 
#>   0.458   0.063
identical(base_scaled$value, fast_scaled$value)
#> [1] TRUE
```

## Correlate the genes

With missing values, each pair of genes uses the cells where both are
measured (`use = "pairwise.complete.obs"`):

``` r

base_cor <- timed(cor(expression, use = "pairwise.complete.obs"))
fast_cor <- timed(bcor(expression, use = "pairwise.complete.obs"))
c(base = base_cor$seconds, blockqr = fast_cor$seconds,
  speedup = round(base_cor$seconds / fast_cor$seconds, 1))
#>    base blockqr speedup 
#>   7.690   0.513  15.000
all.equal(base_cor$value, fast_cor$value)
#> [1] TRUE
```

The correlation matrix recovers the eight modules:

``` r

gene_tree <- hclust(as.dist(1 - fast_cor$value), method = "average")
table(found = cutree(gene_tree, k = 8), true = module)
#>      true
#> found  1  2  3  4  5  6  7  8
#>     1 50  0  0  0  0  0  0  0
#>     2  0 50  0  0  0  0  0  0
#>     3  0  0 50  0  0  0  0  0
#>     4  0  0  0 50  0  0  0  0
#>     5  0  0  0  0 50  0  0  0
#>     6  0  0  0  0  0 50  0  0
#>     7  0  0  0  0  0  0 50  0
#>     8  0  0  0  0  0  0  0 50
```

## Cluster the cells

The number of distances grows with the square of the number of cells, so
this step uses the first 4,000 cells. It works on the standardized data
with each missing value replaced by its gene’s mean (0 after
standardizing), a common choice before clustering:

``` r

cells <- fast_scaled$value[1:4000, ]
cells[is.na(cells)] <- 0
base_dist <- timed(dist(cells))
fast_dist <- timed(bdist(cells, threads = 2))
c(base = base_dist$seconds, blockqr = fast_dist$seconds,
  speedup = round(base_dist$seconds / fast_dist$seconds, 1))
#>    base blockqr speedup 
#>   5.040   0.425  11.900
all.equal(as.numeric(base_dist$value), as.numeric(fast_dist$value))
#> [1] TRUE
```

[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) can
also take the data with the missing values left in. It then handles them
exactly as [`dist()`](https://rdrr.io/r/stats/dist.html) does (skip
coordinates missing in either cell, scale the sum up to all genes). It
still uses matrix products, now also of the pattern of missing values,
which takes about four times the arithmetic, so the gain is smaller than
on complete data:

``` r

cells_with_na <- expression[1:4000, ]
base_dist_na <- timed(dist(cells_with_na))
fast_dist_na <- timed(bdist(cells_with_na, threads = 2))
c(base = base_dist_na$seconds, blockqr = fast_dist_na$seconds,
  speedup = round(base_dist_na$seconds / fast_dist_na$seconds, 1))
#>    base blockqr speedup 
#>   5.840   2.137   2.700
all.equal(as.numeric(base_dist_na$value), as.numeric(fast_dist_na$value))
#> [1] TRUE
```

The `"dist"` object goes straight into
[`hclust()`](https://rdrr.io/r/stats/hclust.html), exactly as before:

``` r

cell_tree <- hclust(fast_dist$value, method = "ward.D2")
table(cutree(cell_tree, k = 4))
#> 
#>    1    2    3    4 
#>  715 1641  716  928
```

## Summary

``` r

data.frame(
    step = c("scale()", "cor(pairwise)", "dist()"),
    base_seconds = c(base_scaled$seconds, base_cor$seconds, base_dist$seconds),
    blockqr_seconds = c(fast_scaled$seconds, fast_cor$seconds, fast_dist$seconds)
)
#>            step base_seconds blockqr_seconds
#> 1       scale()        0.458           0.063
#> 2 cor(pairwise)        7.690           0.513
#> 3        dist()        5.040           0.425
```

All three results match base R:
[`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
bit for bit,
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) and
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) to
rounding error.
