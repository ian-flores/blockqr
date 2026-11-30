# Compatibility with base R

`blockqr` aims to change only speed. This page lists what is guaranteed,
how the tests check it, and the few documented corner cases.

## What you can rely on

- **[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md)
  returns a genuine `"lm"` (or `"mlm"`) object.** It is a copy of
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html) from R 4.5.2 where
  only the internal QR call is swapped.
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html), influence measures,
  weights, offsets, `na.action` and `singular.ok` therefore all use R’s
  own code.
- **[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
  is a copy of [`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html)**
  with only the weighted-least-squares step swapped. Pass it as
  `glm(..., method = bqr_glm.fit)`.
  ([`lm()`](https://rdrr.io/r/stats/lm.html) has no such hook, which is
  why [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md)
  is a separate function.)
- **[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md)
  returns a standard `"qr"` object.** Base
  [`qr.coef()`](https://rdrr.io/r/base/qr.html),
  [`qr.qty()`](https://rdrr.io/r/base/qr.html),
  [`qr.qy()`](https://rdrr.io/r/base/qr.html),
  [`qr.Q()`](https://rdrr.io/r/base/qraux.html),
  [`qr.R()`](https://rdrr.io/r/base/qraux.html),
  [`qr.fitted()`](https://rdrr.io/r/base/qr.html) and
  [`qr.resid()`](https://rdrr.io/r/base/qr.html) work on it.
- **Small problems go straight to base R** (`path = "auto"`, see
  [`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)),
  so their results are bitwise identical to base R.

## What the tests check

The suite runs 5,045 expectations against
[`base::qr()`](https://rdrr.io/r/base/qr.html),
[`.lm.fit()`](https://rdrr.io/r/stats/lmfit.html),
[`lm.fit()`](https://rdrr.io/r/stats/lmfit.html),
[`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html).

- **`rank` and `pivot` are identical** (`expect_identical`). This is
  checked on:
  - random full-rank matrices, tall and square, with `p` below, equal
    to, above, and not a multiple of the block size, and block sizes
    from 1 to 200
  - wide matrices (`n < p`), `p = 1`, `n = 1`, all-zero and empty
    matrices
  - exact collinearity at the start, in the middle, at block boundaries
    and at the end; many duplicated columns; zero columns
  - near-collinearity from `1e-3` to `1e-10`, with `tol` in
    `{1e-7, 1e-4, 1e-3, 0.5}`
  - columns scaled by `1e-8` and `1e8`, including collinearity across a
    `1e16` scale gap
  - [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
    dummy-variable traps
  - a randomized fuzz of 150 designs (300 decompositions) mixing column
    scales, exact linear combinations, and columns within a factor of 2
    of the tolerance
- **Numeric results agree to `1e-10`** (relative, `all.equal`): the
  leading `rank` columns of `qr` and `qraux`, and the base `qr.*`
  functions applied to a `bqr` object. For ill-conditioned full-rank
  designs the tolerance scales with the condition number (capped at
  `1e-6`), because there the two algorithms can only agree to
  `cond(X) * eps`.
- **`NA` patterns are identical**, including on `mtcars` with an
  explicitly aliased term and an aliased copy of a factor.
- [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) and
  [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
  match [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`glm()`](https://rdrr.io/r/stats/glm.html) for coefficients,
  residuals, `effects`,
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) (including
  `se.fit`), [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html), weights and offsets.
  They also match across the binomial, Poisson, Gaussian and Gamma
  families, and `singular.ok = FALSE` errors the same way.
- Non-finite input is an error, as in base. Column names are permuted as
  in [`qr.default()`](https://rdrr.io/r/base/qr.html).

## Documented deviations

1.  **Results agree to rounding, not bitwise.** Blocked code adds
    numbers in a different order. The rank decision can therefore differ
    when a column’s remaining relative norm is within about `1e-9`
    (relative) of `tol`. In targeted tests, columns placed within
    `1e-10` of the threshold flipped in about half the fits; at `1e-9`
    and beyond none did. A plain unblocked re-implementation of `dqrdc2`
    flips in the same window, so this is a property of the threshold
    test, not of blocking: base R’s own results vary at this level
    between BLAS builds. Away from that window (which real data
    essentially never hits) the decisions are identical.
2.  **The dropped-column block of `$qr`** (columns after `rank`)
    contains rounding noise in both base R and `blockqr`, and the noise
    differs. Base R never reads it:
    [`qr.coef()`](https://rdrr.io/r/base/qr.html),
    [`qr.qty()`](https://rdrr.io/r/base/qr.html) and the rest use only
    the first `rank` reflectors.
3.  **Pathological exactly-zero columns.** Suppose an accepted column
    has a norm estimate above `tol` but an exact remaining norm of zero.
    Both codes then leave the estimate in `qraux`, which base R’s
    `dqrsl` misreads. `blockqr` reproduces this rather than fixing it.
    No realistic input triggers it.
4.  [`bqr_coef()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
    returns a full `p x ny` matrix with dimnames, as
    [`qr.coef()`](https://rdrr.io/r/base/qr.html) does.
5.  **[`glm()`](https://rdrr.io/r/stats/glm.html) objects fitted with
    `method = bqr_glm.fit`.**
    [`glm()`](https://rdrr.io/r/stats/glm.html) only fills in default
    `control` settings when the method is `"glm.fit"`, so `fit$control`
    holds exactly what you passed. If you pass the function itself,
    `fit$method` stores the whole function, which makes saved objects
    larger and prints the function. Passing the name,
    `method = "bqr_glm.fit"` (with `blockqr` attached), avoids this.
