# Fit linear models with the blocked QR

`blm()` has the same interface and return value as
[`stats::lm()`](https://rdrr.io/r/stats/lm.html): it returns a genuine
`"lm"` (or `"mlm"`) object, so
[`summary.lm()`](https://rdrr.io/r/stats/summary.lm.html),
[`anova()`](https://rdrr.io/r/stats/anova.html),
[`predict.lm()`](https://rdrr.io/r/stats/predict.lm.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`plot.lm()`](https://rdrr.io/r/stats/plot.lm.html) and other methods
work unchanged. The only difference is the least-squares step: when
[`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)
says blocking pays off for the model matrix (or always, with
`options(blockqr.path = "blocked")`), it uses the blocked Householder QR
of [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md),
with `dqrdc2` pivoting semantics; otherwise it runs base R's own code
([`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html), R's unblocked
LINPACK routine), exactly as [`lm()`](https://rdrr.io/r/stats/lm.html)
does. `blm()` has no `path` argument (it would clash with
[`lm()`](https://rdrr.io/r/stats/lm.html)'s interface); the choice is
made by `options(blockqr.path = )`, see
[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md).

## Usage

``` r
blm(
  formula,
  data,
  subset,
  weights,
  na.action,
  method = "qr",
  model = TRUE,
  x = FALSE,
  y = FALSE,
  qr = TRUE,
  singular.ok = TRUE,
  contrasts = NULL,
  offset,
  ...
)
```

## Arguments

- formula:

  an object of class
  `"`[`formula`](https://rdrr.io/r/stats/formula.html)`"` (or one that
  can be coerced to that class): a symbolic description of the model to
  be fitted. The details of model specification are given under
  ‘Details’.

- data:

  an optional data frame, list or environment (or object coercible by
  [`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html) to a data
  frame) containing the variables in the model. If not found in `data`,
  the variables are taken from `environment(formula)`, typically the
  environment from which `lm` is called.

- subset:

  an optional vector specifying a subset of observations to be used in
  the fitting process. (See additional details about how this argument
  interacts with data-dependent bases in the ‘Details’ below.)

- weights:

  an optional vector of weights to be used in the fitting process.
  Should be `NULL` or a numeric vector. If non-NULL, weighted least
  squares is used with weights `weights` (that is, minimizing
  `sum(w*e^2)`); otherwise ordinary least squares is used. See also
  ‘Details’,

- na.action:

  a function which indicates what should happen when the data contain
  `NA`s. The default is set by the `na.action` setting of
  [`options`](https://rdrr.io/r/base/options.html), and is
  [`na.fail`](https://rdrr.io/r/stats/na.fail.html) if that is unset.
  The ‘factory-fresh’ default is
  [`na.omit`](https://rdrr.io/r/stats/na.fail.html). Another possible
  value is `NULL`, no action. Value
  [`na.exclude`](https://rdrr.io/r/stats/na.fail.html) can be useful.

- method:

  the method to be used; for fitting, currently only `method = "qr"` is
  supported; `method = "model.frame"` returns the model frame (the same
  as with `model = TRUE`, see below).

- model, x, y, qr:

  logicals. If `TRUE` the corresponding components of the fit (the model
  frame, the model matrix, the response, the QR decomposition) are
  returned.

- singular.ok:

  logical. If `FALSE` (the default in S but not in R) a singular fit is
  an error.

- contrasts:

  an optional list. See the `contrasts.arg` of
  [`model.matrix.default`](https://rdrr.io/r/stats/model.matrix.html).

- offset:

  this can be used to specify an *a priori* known component to be
  included in the linear predictor during fitting. This should be `NULL`
  or a numeric vector or matrix of extents matching those of the
  response. One or more [`offset`](https://rdrr.io/r/stats/offset.html)
  terms can be included in the formula instead or as well, and if more
  than one are specified their sum is used. See
  [`model.offset`](https://rdrr.io/r/stats/model.extract.html).

- ...:

  For [`lm()`](https://rdrr.io/r/stats/lm.html): additional arguments to
  be passed to the low level regression fitting functions (see below).

## Value

An object of class `"lm"` (or `c("mlm", "lm")`), see
[`stats::lm()`](https://rdrr.io/r/stats/lm.html). The `call` component
records the call to `blm()`.

## Details

[`lm()`](https://rdrr.io/r/stats/lm.html) has no hook for a fitting
method, hence a separate function. Only `method = "qr"` (and
`"model.frame"`) are supported, as in
[`lm()`](https://rdrr.io/r/stats/lm.html). For
[`glm()`](https://rdrr.io/r/stats/glm.html) use
`method = "bqr_glm.fit"`.

## See also

[`stats::lm()`](https://rdrr.io/r/stats/lm.html),
[`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md),
[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)

## Examples

``` r
fit <- blm(mpg ~ factor(cyl) + hp + wt, data = mtcars)
all.equal(coef(fit), coef(lm(mpg ~ factor(cyl) + hp + wt, data = mtcars)))
#> [1] TRUE
summary(fit)
#> 
#> Call:
#> blm(formula = mpg ~ factor(cyl) + hp + wt, data = mtcars)
#> 
#> Residuals:
#>     Min      1Q  Median      3Q     Max 
#> -4.2612 -1.0320 -0.3210  0.9281  5.3947 
#> 
#> Coefficients:
#>              Estimate Std. Error t value Pr(>|t|)    
#> (Intercept)  35.84600    2.04102  17.563 2.67e-16 ***
#> factor(cyl)6 -3.35902    1.40167  -2.396 0.023747 *  
#> factor(cyl)8 -3.18588    2.17048  -1.468 0.153705    
#> hp           -0.02312    0.01195  -1.934 0.063613 .  
#> wt           -3.18140    0.71960  -4.421 0.000144 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Residual standard error: 2.44 on 27 degrees of freedom
#> Multiple R-squared:  0.8572, Adjusted R-squared:  0.8361 
#> F-statistic: 40.53 on 4 and 27 DF,  p-value: 4.869e-11
#> 
anova(fit)
#> Analysis of Variance Table
#> 
#> Response: mpg
#>             Df Sum Sq Mean Sq F value    Pr(>F)    
#> factor(cyl)  2 824.78  412.39 69.2546 2.341e-11 ***
#> hp           1  24.09   24.09  4.0463 0.0543460 .  
#> wt           1 116.39  116.39 19.5458 0.0001442 ***
#> Residuals   27 160.78    5.95                      
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```
