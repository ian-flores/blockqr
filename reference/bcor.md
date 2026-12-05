# Fast covariance and correlation

`bcor()`, `bcov()` and `bvar()` have the same interface and return
values as [`stats::cor()`](https://rdrr.io/r/stats/cor.html),
[`stats::cov()`](https://rdrr.io/r/stats/cor.html) and
[`stats::var()`](https://rdrr.io/r/stats/cor.html), including every
`use =` option, missing-value handling, dimnames, the clamping of
correlations to \[-1, 1\] and the "standard deviation is zero" warning.
The difference is the Pearson kernel: base R computes one long-double
dot product per pair of columns, while these functions center the data
once (with base R's two-pass mean) and form all cross products with a
single level-3 BLAS call (`dsyrk` / `dgemm`), which is much faster for
many columns and benefits from a multithreaded BLAS.

## Usage

``` r
bcor(
  x,
  y = NULL,
  use = "everything",
  method = c("pearson", "kendall", "spearman"),
  threads = getOption("blockqr.threads"),
  path = getOption("blockqr.path", "auto")
)

bcov(
  x,
  y = NULL,
  use = "everything",
  method = c("pearson", "kendall", "spearman"),
  threads = getOption("blockqr.threads"),
  path = getOption("blockqr.path", "auto")
)

bvar(x, y = NULL, na.rm = FALSE, use, path = getOption("blockqr.path", "auto"))
```

## Arguments

- x:

  a numeric vector, matrix or data frame.

- y:

  `NULL` (default) or a vector, matrix or data frame with compatible
  dimensions to `x`. The default is equivalent to `y = x` (but more
  efficient).

- use:

  an optional character string giving a method for computing covariances
  in the presence of missing values. This must be (an abbreviation of)
  one of the strings `"everything"`, `"all.obs"`, `"complete.obs"`,
  `"na.or.complete"`, or `"pairwise.complete.obs"`.

- method:

  a character string indicating which correlation coefficient (or
  covariance) is to be computed. One of `"pearson"` (default),
  `"kendall"`, or `"spearman"`: can be abbreviated.

- threads:

  Number of threads for the Kendall and Spearman kernels (ignored if the
  package was built without OpenMP support; the Pearson kernel uses the
  BLAS's own threads). Defaults to `getOption("blockqr.threads")`, or
  else the number of physical cores. `bvar()` has no such argument,
  since it only computes Pearson (co)variances.

- path:

  `"auto"` (default) uses the fast kernels when base R's work is at
  least `getOption("blockqr.cov_work_min", 1e5)`, and the `stats`
  function otherwise. The work is `nrow(x) * ncol(x) * ncol(y)`, with
  `nrow(x)` squared for Kendall (base R compares every pair of
  observations) and multiplied by 100 for pairwise Spearman (base R
  loops over pairs of columns in R). `"blocked"` always uses the fast
  kernels and `"base"` always the `stats` function. Defaults to
  `getOption("blockqr.path", "auto")`.

- na.rm:

  logical. Should missing values be removed?

## Value

As for [`stats::cor()`](https://rdrr.io/r/stats/cor.html),
[`stats::cov()`](https://rdrr.io/r/stats/cor.html) and
[`stats::var()`](https://rdrr.io/r/stats/cor.html).

## Details

Results agree with base R to rounding error (relative differences
typically of order `1e-14`), not bit for bit, because BLAS accumulates
in double rather than long double precision. Column means, variances and
the scales of correlations use compensated (Neumaier) summation in
double precision, which is at least as accurate as base R's long double
and, unlike long double, runs at full speed on every platform.

For `use = "pairwise.complete.obs"`, all pairwise sums are built from a
few matrix products of the zero-filled data and its missingness pattern,
after shifting every column by its mean. Any pair for which that
one-pass formula would lose more than about three digits is recomputed
with base R's exact two-pass loop. Pairs within that limit keep the
one-pass result, so on badly scaled data (for example columns sharing a
large offset such as `1e8`, with missingness that differs between pairs)
the difference from base R can be larger than usual: up to about `1e-11`
has been measured.

Spearman correlations rank the data as base R does and then use the fast
Pearson kernel. With `use = "pairwise.complete.obs"`, base R re-ranks
the rows shared by every pair of columns in an R loop; `bcor()` sorts
each column once and reads off each pair's ranks in a single pass, in C
and in parallel. (Inputs with no rows or a single column take base R's
own path, whose `diag(diag(r))` step can fail for one column.)

Kendall correlations use Knight's `O(n log n)` algorithm (sorting and
counting inversions) instead of base R's comparison of every pair of
observations, which is `O(n^2)` per pair of columns. The counts are
exact integers and the final arithmetic follows base R, so results are
identical to [`stats::cor()`](https://rdrr.io/r/stats/cor.html),
including every `use =` option and the per-pair warnings of
`use = "pairwise.complete.obs"`. Pairs of columns are spread over
`threads` threads where the package was built with OpenMP; results do
not depend on the number of threads. One difference: with
`use = "everything"`, no `y` and a column containing `NA`, base R reads
an uninitialized value and may warn "the standard deviation is zero" at
random; `bcor()` does not.

## See also

[`stats::cor()`](https://rdrr.io/r/stats/cor.html)

## Examples

``` r
x <- matrix(rnorm(2000), 200, 10)
all.equal(bcor(x), cor(x))
#> [1] TRUE
x[sample(length(x), 50)] <- NA
all.equal(bcor(x, use = "pairwise.complete.obs"),
          cor(x, use = "pairwise.complete.obs"))
#> [1] TRUE
```
