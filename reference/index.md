# Function *reference.*

# Function *reference.*

Find an R function by task, then open its documentation for arguments
and examples.

## Use it everywhere

Switch every package to the fast versions, without editing code.

[`blockqr_enable()`](https://ian-flores.github.io/blockqr/reference/blockqr_enable.md)[`blockqr_disable()`](https://ian-flores.github.io/blockqr/reference/blockqr_enable.md)[`blockqr_enabled()`](https://ian-flores.github.io/blockqr/reference/blockqr_enable.md)

Use blockqr everywhere, without changing any code

## Model fitting

Drop-in replacements for [`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html) fitting.

[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md)

Fit linear models with the blocked QR

[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)

Fitter function for GLMs using the blocked QR

[`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md)[`bqr_lm.wfit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md)

Fitter functions for linear models using the blocked QR

[`bqr_lm_fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm_fit.md)

Least-squares fit with the blocked QR (a
[`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html) equivalent)

## Covariance and correlation

Drop-in replacements for [`cor()`](https://rdrr.io/r/stats/cor.html),
[`cov()`](https://rdrr.io/r/stats/cor.html) and
[`var()`](https://rdrr.io/r/stats/cor.html).

[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md)[`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md)[`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md)

Fast covariance and correlation

## Distances

Drop-in replacement for [`dist()`](https://rdrr.io/r/stats/dist.html).

[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)

Fast distance matrices

## Scaling and time series

Drop-in replacements for [`scale()`](https://rdrr.io/r/base/scale.html),
[`acf()`](https://rdrr.io/r/stats/acf.html) and
[`filter()`](https://rdrr.io/r/stats/filter.html).

[`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)

Fast centering and scaling of matrix columns

[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)

Fast auto- and cross-correlation via the FFT

[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)

Fast linear filtering (moving averages and convolutions)

## QR decomposition

[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md)

Blocked QR decomposition with dqrdc2 (LINPACK) semantics

[`bqr_qty()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)[`bqr_qy()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)[`bqr_coef()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)

Blocked application of Q and Q^T, and least-squares coefficients

## Configuration

[`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)

Decide whether the blocked algorithm is used

[`blockqr`](https://ian-flores.github.io/blockqr/reference/blockqr-package.md)[`blockqr-package`](https://ian-flores.github.io/blockqr/reference/blockqr-package.md)

blockqr: Faster Drop-in Replacements for Base R Numerical Routines

## Functions by task
