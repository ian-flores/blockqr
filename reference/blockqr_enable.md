# Use blockqr everywhere, without changing any code

`blockqr_enable()` replaces the base R functions that `blockqr` speeds
up with `blockqr`'s versions, for the rest of the session. Your own code
and every installed package that calls
[`lm()`](https://rdrr.io/r/stats/lm.html),
[`cor()`](https://rdrr.io/r/stats/cor.html),
[`dist()`](https://rdrr.io/r/stats/dist.html) and the others then get
the fast versions without being edited. `blockqr_disable()` puts the
originals back.

## Usage

``` r
blockqr_enable(quiet = FALSE)

blockqr_disable()

blockqr_enabled()
```

## Arguments

- quiet:

  If `FALSE` (the default), say what was replaced.

## Value

`blockqr_enable()` and `blockqr_disable()` return, invisibly, the names
of the functions replaced or restored. `blockqr_enabled()` returns
`TRUE` or `FALSE`.

## Details

The functions replaced, in the `stats` and `base` namespaces:

|  |  |
|----|----|
| base R | replaced by |
| [`lm()`](https://rdrr.io/r/stats/lm.html), [`lm.fit()`](https://rdrr.io/r/stats/lmfit.html), [`lm.wfit()`](https://rdrr.io/r/stats/lmfit.html) | [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md), [`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md), [`bqr_lm.wfit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md) |
| [`glm.fit()`](https://rdrr.io/r/stats/glm.html) (so also [`glm()`](https://rdrr.io/r/stats/glm.html)) | [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md) |
| [`qr()`](https://rdrr.io/r/base/qr.html) on a matrix | [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md) |
| [`cor()`](https://rdrr.io/r/stats/cor.html), [`cov()`](https://rdrr.io/r/stats/cor.html), [`var()`](https://rdrr.io/r/stats/cor.html) | [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md) |
| [`dist()`](https://rdrr.io/r/stats/dist.html) | [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) |
| [`scale()`](https://rdrr.io/r/base/scale.html) on a matrix | [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md) |
| [`acf()`](https://rdrr.io/r/stats/acf.html) | [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) |
| [`filter()`](https://rdrr.io/r/stats/filter.html) ([`stats::filter()`](https://rdrr.io/r/stats/filter.html), not `dplyr::filter()`) | [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md) |

Each replacement takes the same arguments as the original and evaluates
the same call, so results, printed calls, warnings and errors read as
they did before. A call with an argument `blockqr` does not have, such
as `qr(x, LAPACK = TRUE)`, goes to the original. As always, small inputs
are handed to base R (see option `blockqr.path` in
[blockqr-package](https://ian-flores.github.io/blockqr/reference/blockqr-package.md)).

The results are the ones the `b` functions give when called directly:
the same as base R's up to rounding in the last digits, with the
exceptions listed on the
[Compatibility](https://ian-flores.github.io/blockqr/articles/compatibility.html)
page.

## What is and is not covered

Packages that are already loaded keep their own reference to a function
they import by name (`importFrom(stats, cor)`). `blockqr_enable()`
updates those references too, and `blockqr_disable()` restores them.
Packages loaded later pick up the replacements by themselves.

Not covered: a copy of a function that some code saved earlier
(`f <- stats::cor`), and compiled code that calls R's C routines
directly.

The switch lasts until `blockqr_disable()` or the end of the session. To
have it on in every session, add `blockqr::blockqr_enable()` to your
`.Rprofile`.

## Examples

``` r
x <- matrix(rnorm(2000 * 20), nrow = 2000)
before <- cor(x)

blockqr_enable()
#> blockqr is on for: lm, lm.fit, lm.wfit, glm.fit, qr, cor, cov, var, dist, scale, acf, filter. Turn it off with blockqr_disable().
blockqr_enabled()
#> [1] TRUE
after <- cor(x)          # runs bcor()
all.equal(before, after)
#> [1] TRUE
blockqr_disable()
```
