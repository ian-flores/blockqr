# Example: comparing sites by which species they contain

An ecologist has presence/absence records for a few hundred species at a
few thousand survey sites and wants to group sites with similar
communities. The usual measure is the Jaccard distance, which R computes
with `dist(method = "binary")`. The same applies to shopping baskets
(which products were bought) and binary molecular fingerprints. Base R
is slow at this: it handles each pair of sites one value at a time.
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
packs 64 presence/absence values into each machine word and compares
whole words at once, and returns exactly the same numbers.

The timings below were produced when this site was built, on a GitHub
Actions runner (a small virtual machine), so treat them as illustrative.
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
spreads its work over several threads only when the package was built
with OpenMP. The default macOS toolchain builds without it, so there it
runs on one thread. Even on one thread the gain here is large.

``` r

library(blockqr)
library(tibble)
source("_example-helpers.R")
omp <- .Call(blockqr:::C_has_openmp)
c(OpenMP = omp, cores = parallel::detectCores())
#> OpenMP  cores 
#>      1      4
```

## The data

Simulated surveys of 300 species. Each site belongs to one of five
habitats, and each habitat has its own set of common species. Most
species are absent from most sites, as in real survey data.

``` r

set.seed(5)
n_species <- 300
habitat_prev <- matrix(rbeta(5 * n_species, 0.4, 4), 5, n_species)
surveys <- function(n_sites) {
    habitat <- sample(5, n_sites, replace = TRUE)
    p <- habitat_prev[habitat, ]
    x <- matrix(rbinom(length(p), 1, p), n_sites, n_species)
    structure(x, habitat = habitat)
}
x <- surveys(3000)
mean(x)  # share of site-species cells where the species was found
#> [1] 0.09057444
```

## Jaccard distances at growing size

Each size is timed once with
[`dist()`](https://rdrr.io/r/stats/dist.html) and three times with
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md).
The binary method is exact counting, so the results are not only close,
they are identical:

``` r

sizes <- c(1000, 2000, 4000)
runs <- lapply(sizes, function(n) {
    x <- surveys(n)
    t_base <- ex_time(dist(x, method = "binary"), times = 1)
    t_fast <- ex_time(bdist(x, method = "binary"), times = 3)
    same <- identical(as.vector(attr(t_base, "value")),
                      as.vector(attr(t_fast, "value")))
    tibble(case      = sprintf("%s sites", format(n, big.mark = ",")),
           base      = as.numeric(t_base),
           fast      = as.numeric(t_fast),
           speedup   = round(base / fast),
           identical = same)
})
timing <- do.call(rbind, runs)
timing
#> # A tibble: 3 × 5
#>   case          base    fast speedup identical
#>   <chr>        <dbl>   <dbl>   <dbl> <lgl>    
#> 1 1,000 sites  0.597 0.00600      99 TRUE     
#> 2 2,000 sites  2.42  0.0130      186 TRUE     
#> 3 4,000 sites 10.1   0.0440      229 TRUE
```

``` r

ex_time_chart(timing[, c("case", "base", "fast")],
              title = "Binary (Jaccard) distances, 300 species",
              base_label = "dist()", fast_label = "bdist()")
```

![Paired horizontal bars of seconds taken by dist(method = 'binary') and
bdist(method = 'binary') for 1,000, 2,000 and 4,000 sites with 300
species. The base R bars take seconds and grow with size; the blockqr
bars are barely visible. Each pair is labelled with the
speedup.](ex-binary_files/figure-html/timing-chart-1.png)

## Use the distances

The result is an ordinary `"dist"` object. Jaccard similarity is one
minus the distance. Here is the site most similar to the first site, and
a clustering of all 3,000 sites that recovers the five habitats:

``` r

habitat <- attr(x, "habitat")
d <- bdist(x, method = "binary")
sim_to_first <- 1 - as.matrix(d)[1, -1]
tibble(most_similar_site  = unname(which.max(sim_to_first)) + 1,
       jaccard_similarity = round(max(sim_to_first), 2))
#> # A tibble: 1 × 2
#>   most_similar_site jaccard_similarity
#>               <dbl>              <dbl>
#> 1              1913               0.32
tree <- hclust(d, method = "average")
table(cluster = cutree(tree, k = 5), habitat = habitat)
#>        habitat
#> cluster   1   2   3   4   5
#>       1   1   1 604   0   0
#>       2 621   0   0   3   0
#>       3   0   0   0   1 555
#>       4   1   0   1 632   0
#>       5   0 580   0   0   0
```

Missing records (`NA`) are handled as in base R: each pair of sites uses
only the species recorded at both.

``` r

x_na <- x[1:1000, ]
x_na[sample(length(x_na), 2000)] <- NA
identical(as.vector(dist(x_na, method = "binary")),
          as.vector(bdist(x_na, method = "binary")))
#> [1] TRUE
```

## Larger problems, stored results

These numbers come from the stored benchmarks in the package: 3,000 rows
with 20, 100 and 1,000 binary columns, on a 16-core ARM server (Google
Cloud, Neoverse-V2, OpenMP build). A MacBook Pro on one thread gave
similar one-thread numbers (41x to 330x).

``` r

bench_dir <- system.file("bench", package = "blockqr")
read_binary <- function(file, label) {
    d <- read.csv(file.path(bench_dir, file))
    d <- d[d$kernel == "binary", ]
    tibble(x = as.numeric(sub("3000x", "", d$size)), speedup = d$speedup,
           group = label)
}
stored <- rbind(read_binary("gcp/arm/misc-1.csv", "1 thread"),
                read_binary("gcp/arm/misc-16.csv", "16 threads"))
ex_speedup_chart(stored, xlab = "binary columns (species)",
                 title = "Stored results: binary dist(), 3,000 rows, ARM server")
```

![Line chart of bdist(method = 'binary') speedup over dist() for 3,000
rows against the number of binary columns, on log scales. On the ARM
server with one thread the speedup rises from about 37x at 20 columns to
about 250x at 1,000; with 16 threads from about 50x to about
800x.](ex-binary_files/figure-html/stored-1.png)

The gain grows with the number of columns, because
[`dist()`](https://rdrr.io/r/stats/dist.html) touches each value of each
pair while
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
handles 64 at once. With 1,000 columns on the ARM server, base R took 28
seconds and
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
0.03 seconds. On the same servers a binary
[`dist()`](https://rdrr.io/r/stats/dist.html) of 50,000 rows took base R
24 minutes on ARM;
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
took about a second.

## When it does not help

- **Tiny problems.** Below about a million units of work (rows squared
  times columns)
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  simply calls [`dist()`](https://rdrr.io/r/stats/dist.html).
- **Values other than 0 and 1.** Like
  [`dist()`](https://rdrr.io/r/stats/dist.html),
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  treats every non-zero value as present. Abundance data should be
  compared with a different measure (for example Bray-Curtis, which
  neither function offers), not converted silently.
- **Data containing `Inf`.** These are passed to
  [`dist()`](https://rdrr.io/r/stats/dist.html), which warns once per
  non-finite value.
- **The memory for the result.** It is the same as for
  [`dist()`](https://rdrr.io/r/stats/dist.html): `8 * n^2 / 2` bytes, or
  10 GB for 50,000 sites.
