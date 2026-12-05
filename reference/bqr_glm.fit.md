# Fitter function for GLMs using the blocked QR

A drop-in replacement for
[`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html), meant to be used
as `glm(..., method = "bqr_glm.fit")` (with blockqr attached) or
`glm(..., method = bqr_glm.fit)`. The string form is preferable: with
the function form [`glm()`](https://rdrr.io/r/stats/glm.html) stores the
whole function in `fit$method`. Either way
[`glm()`](https://rdrr.io/r/stats/glm.html) does not fill in defaults
for `fit$control` (it only does so for `"glm.fit"`). It runs the same
IRLS iterations as [`glm.fit()`](https://rdrr.io/r/stats/glm.html); the
weighted least-squares step of each iteration uses
[`bqr_lm_fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm_fit.md)
instead of R's internal `Cdqrls`. The code is that of R's `stats`
package (R 4.5.2, GPL (\>= 2)) with only that call replaced.

## Usage

``` r
bqr_glm.fit(
  x,
  y,
  weights = rep.int(1, nobs),
  start = NULL,
  etastart = NULL,
  mustart = NULL,
  offset = rep.int(0, nobs),
  family = gaussian(),
  control = list(),
  intercept = TRUE,
  tol = control$tol %||% min(1e-07, control$epsilon/1000),
  wtol = control$wtol %||% 0,
  singular.ok = TRUE
)
```

## Arguments

- x, y:

  For `glm`: logical values indicating whether the response vector and
  model matrix used in the fitting process should be returned as
  components of the returned value.

  For `glm.fit`: `x` is a design matrix of dimension `n * p`, and `y` is
  a vector of observations of length `n`.

- weights:

  an optional vector of ‘prior weights’ to be used in the fitting
  process. Should be `NULL` or a numeric vector.

- start:

  starting values for the parameters in the linear predictor.

- etastart:

  starting values for the linear predictor.

- mustart:

  starting values for the vector of means.

- offset:

  this can be used to specify an *a priori* known component to be
  included in the linear predictor during fitting. This should be `NULL`
  or a numeric vector of length equal to the number of cases. One or
  more [`offset`](https://rdrr.io/r/stats/offset.html) terms can be
  included in the formula instead or as well, and if more than one is
  specified their sum is used. See
  [`model.offset`](https://rdrr.io/r/stats/model.extract.html).

- family:

  a description of the error distribution and link function to be used
  in the model. For `glm` this can be a character string naming a family
  function, a family function or the result of a call to a family
  function. For `glm.fit` only the third option is supported. (See
  [`family`](https://rdrr.io/r/stats/family.html) for details of family
  functions.)

- control:

  a list of parameters for controlling the fitting process. For
  `glm.fit` this is passed to
  [`glm.control`](https://rdrr.io/r/stats/glm.control.html).

- intercept:

  logical. Should an intercept be included in the *null* model?

- tol:

  Tolerance for the rank decision in the least-squares step; by default
  `min(1e-7, control$epsilon / 1000)`, as in every R version.

- wtol:

  Prior weights of at most `wtol * sum(weights)` are treated as zero.
  These two arguments match those that R-devel adds to
  [`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html) (and that
  [`glm.control()`](https://rdrr.io/r/stats/glm.control.html) there
  accepts); with them, R-devel also leaves cases with zero prior weight
  out of the AIC, and `bqr_glm.fit()` does so on exactly the R versions
  that do.

- singular.ok:

  logical; if `FALSE` a singular fit is an error.

## Value

See [`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html).

## Examples

``` r
fit <- glm(cbind(ncases, ncontrols) ~ agegp + tobgp + alcgp,
           data = esoph, family = binomial(), method = "bqr_glm.fit")
ref <- glm(cbind(ncases, ncontrols) ~ agegp + tobgp + alcgp,
           data = esoph, family = binomial())
all.equal(coef(fit), coef(ref))
#> [1] TRUE
```
