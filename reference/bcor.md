# Fast covariance and correlation

`bcor()`, `bcov()` and `bvar()` have the same interface and return
values as [`stats::cor()`](https://rdrr.io/r/stats/cor.html),
[`stats::cov()`](https://rdrr.io/r/stats/cor.html) and
[`stats::var()`](https://rdrr.io/r/stats/cor.html), including every
`use =` option, missing-value handling, dimnames, the clamping of
correlations to \[-1, 1\] and the "standard deviation is zero" warning.
The difference is the Pearson kernel: base R computes one long-double
dot product per pair of columns, while these functions centre the data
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
  path = getOption("blockqr.path", "auto")
)

bcov(
  x,
  y = NULL,
  use = "everything",
  method = c("pearson", "kendall", "spearman"),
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

- path:

  `"auto"` (default) uses the BLAS kernel when the work
  `nrow(x) * ncol(x) * ncol(y)` is at least
  `getOption("blockqr.cov_work_min", 1e5)` and the `stats` function
  otherwise; `"blocked"` always uses the BLAS kernel and `"base"` always
  the `stats` function. Defaults to `getOption("blockqr.path", "auto")`.

- na.rm:

  logical. Should missing values be removed?

## Value

As for [`stats::cor()`](https://rdrr.io/r/stats/cor.html),
[`stats::cov()`](https://rdrr.io/r/stats/cor.html) and
[`stats::var()`](https://rdrr.io/r/stats/cor.html).

## Details

Results agree with base R to rounding error (relative differences of
order `1e-14`), not bit for bit, because BLAS accumulates in double
rather than long double precision. Column means, variances and the
scales of correlations are still accumulated in long double.

For `use = "pairwise.complete.obs"`, all pairwise sums are built from a
few matrix products of the zero-filled data and its missingness pattern,
after shifting every column by its mean. Any pair for which that
one-pass formula would lose more than about three digits is recomputed
with base R's exact two-pass loop.

Spearman correlations rank the data as base R does and then use the fast
Pearson kernel, except with `use = "pairwise.complete.obs"`, where base
R re-ranks every pair separately; that case and all Kendall correlations
are passed to the `stats` functions unchanged.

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
