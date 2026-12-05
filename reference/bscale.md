# Fast centering and scaling of matrix columns

`bscale()` has the same interface and returns *exactly* the same result
as [`base::scale()`](https://rdrr.io/r/base/scale.html) (bit for bit,
with the same `"scaled:center"` and `"scaled:scale"` attributes): column
means with `na.rm = TRUE`, root mean squares over the non-missing values
with divisor `max(1, n - 1)`. It does each column in one pass in C
instead of building the temporary matrices of
[`sweep()`](https://rdrr.io/r/base/sweep.html) and
[`apply()`](https://rdrr.io/r/base/apply.html).

## Usage

``` r
bscale(
  x,
  center = TRUE,
  scale = TRUE,
  path = getOption("blockqr.path", "auto")
)
```

## Arguments

- x:

  a numeric matrix(like object).

- center:

  either a logical value or numeric-alike vector of length equal to the
  number of columns of `x`, where ‘numeric-alike’ means that
  [`as.numeric`](https://rdrr.io/r/base/numeric.html)`(.)` will be
  applied successfully if
  [`is.numeric`](https://rdrr.io/r/base/numeric.html)`(.)` is not true.

- scale:

  either a logical value or a numeric-alike vector of length equal to
  the number of columns of `x`.

- path:

  `"auto"` (default) uses the C kernel for matrices with at least
  `getOption("blockqr.scale_min", 1e4)` entries and
  [`base::scale()`](https://rdrr.io/r/base/scale.html) otherwise;
  `"blocked"` and `"base"` force one or the other. Defaults to
  `getOption("blockqr.path", "auto")`. Complex and other non-numeric
  input always goes to
  [`base::scale()`](https://rdrr.io/r/base/scale.html).

## Value

As for [`base::scale()`](https://rdrr.io/r/base/scale.html).

## See also

[`base::scale()`](https://rdrr.io/r/base/scale.html)

## Examples

``` r
x <- matrix(rnorm(2e4), 1e3)
identical(bscale(x), scale(x))
#> [1] TRUE
```
