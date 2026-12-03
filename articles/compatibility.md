# Compatibility with base R

`blockqr` aims to change only speed. This page lists what is guaranteed,
how the tests check it, and the few documented corner cases: first for
the QR decomposition and model fits, then for the other functions.

## In short

Every function returns what its base R counterpart returns, with the
same `NA` handling, attributes, errors and warnings. Values agree to
rounding error;
[`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
and binary
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) are
identical bit for bit. Small inputs go straight to base R
(`path = "auto"`), so they are identical too. The sections below give
the details and the documented exceptions, first for the QR
decomposition and model fits, then for the other functions.

## Linear models and the QR decomposition

### What you can rely on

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

### What the tests check

The whole suite runs about 16,500 expectations. For the QR code, it runs
about 5,000 against [`base::qr()`](https://rdrr.io/r/base/qr.html),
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

### Documented deviations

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
6.  **Ill-conditioned designs.** Coefficients agree with base R to about
    `1e-15` relative on well-conditioned designs. As the condition
    number grows both lose digits, and they do not lose the same ones:
    on the Longley data `blockqr`’s coefficients are about 40 times
    further from the exact answer than base R’s, on random
    ill-conditioned designs about as far (see
    [Validation](https://ian-flores.github.io/blockqr/articles/validation.html#accuracy)).
    Code that tests coefficients with
    [`identical()`](https://rdrr.io/r/base/identical.html), or iterative
    fits ([`nls()`](https://rdrr.io/r/stats/nls.html),
    [`optim()`](https://rdrr.io/r/stats/optim.html) around a fit) that
    magnify the last bits, can see the difference.
7.  **Several responses** (`lm(cbind(y1, y2) ~ x)`) give the same bits
    as fitting each response alone, as in base R.
    [`bqr_qty()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md),
    [`bqr_qy()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
    and
    [`bqr_coef()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
    with a matrix apply the reflectors to all columns at once for speed,
    so there a column’s last bits can depend on the others.

## Correlation, distances, scaling and time series

Each of these functions copies the argument handling of the base R
function it replaces and swaps only the computation. With
`path = "auto"` (the default), small inputs go to base R itself, so
their results are identical to base R.

| function | values | same as base R, exactly |
|----|----|----|
| [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md) | agree to rounding (about `1e-16` relative); Kendall: identical | `NA` pattern for every `use =` option, dimnames, clamping to \[-1, 1\], errors, “standard deviation is zero” warning |
| [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) | agree to rounding (about `1e-15` relative); binary: identical | `NA` handling and rescaling when coordinates are missing, all attributes except `call` |
| [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md) | identical, bit for bit | `"scaled:center"` / `"scaled:scale"` attributes, dimnames, errors |
| [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) | agree to rounding (about `1e-15` relative to the lag-0 value) | every component of the `"acf"` object except the values |
| [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md) | agree to rounding (identical in the benchmarks) | `NA` positions, `"ts"` attributes, errors |

### What the tests check

Every test compares against the base R function itself, on the same
input:

- **[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
  [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
  [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md)**
  (about 9,800 expectations): all five `use =` options, with and without
  `y`, Pearson and Spearman; vectors, integer, logical and data-frame
  input; `NA`, `NaN` and `Inf`; constant and all-missing columns; pairs
  of columns with no observations in common; `n` of 0, 1 and 2; badly
  conditioned columns (offsets of `1e8`, values near `1e150` and
  `1e-150`, and a bimodal column whose pairwise subsets see only one
  mode); and 30 random shapes and missing-value patterns. Warnings and
  error messages must match.
- **[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)**
  (about 1,150): all six methods with `p` of 0.5 and 3 for Minkowski;
  `NA`, `NaN`, `Inf` and all-missing rows; `n` of 0, 1 and 2; labels,
  `diag` and `upper`; near-duplicate rows, tight distant clusters, exact
  duplicates and extreme scales for the euclidean shortcut; binary data
  across 64-bit word boundaries; and 1 vs 2 threads, which must give
  identical results.
- **[`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)**:
  every combination of `center` and `scale` (logical and numeric), with
  `NA`, `NaN`, `Inf`, constant, empty and integer columns; compared with
  [`identical()`](https://rdrr.io/r/base/identical.html).
- **[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)**:
  all three types, `lag.max` from 0 to beyond the series length,
  `demean = FALSE`, large offsets, multivariate series, `ts`
  frequencies, missing values with `na.pass` (including lags with no
  pairs), zero variance and the error cases.
- **[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)**:
  filter lengths from 1 to the series length, one- and two-sided,
  circular or not, `NA`, `NaN` and `Inf`, multivariate series, the
  recursive method, and a series with a `1e12` spike.

### Documented deviations

1.  **Rounding.**
    [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md),
    [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md),
    Kendall correlations and
    [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
    give base R’s exact bits, except euclidean
    [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
    when it uses the Gram shortcut (see 3; set
    `options(blockqr.dist_gram_min = Inf)` to turn it off). Pearson and
    Spearman correlations, the Gram shortcut and
    [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
    form their sums in a different order (by BLAS or by the FFT), so
    they agree to rounding, not bit for bit. That matters mostly for
    exact ties: two distances or correlations that are equal in base R
    can differ in the last bit, which can change a rank or the order in
    which [`hclust()`](https://rdrr.io/r/stats/hclust.html) merges.
2.  **[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
    / [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
    with `use = "pairwise.complete.obs"`** use a one-pass formula on
    mean-shifted data. Any pair where that formula would lose more than
    about three digits is recomputed with base R’s two-pass loop, so
    accuracy matches base R.
3.  **Euclidean
    [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)**
    uses `|a - b|^2 = |a|^2 + |b|^2 - 2 a.b`. Pairs that are close
    relative to their distance from the column means are recomputed
    directly, so near-duplicate rows are as accurate as in base R. With
    missing values the same identity is applied to the coordinates each
    pair shares, with the same direct recomputation.
4.  **`call` attributes** record the call to the `blockqr` function, as
    [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md)
    does.
5.  **Kendall correlations** are identical to base R, with one
    exception: for `use = "everything"` without `y`, when a column
    contains `NA`, base R’s C code reads an uninitialized value and
    sometimes warns “the standard deviation is zero” (the values are the
    same either way).
    [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
    never raises that spurious warning.
6.  **Handed to base R unchanged:** `type = "partial"` in
    [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
    ([`pacf()`](https://rdrr.io/r/stats/acf.html)),
    `method = "recursive"` and series with `Inf` in
    [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md),
    and `method = "binary"` on data with `Inf` in
    [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
    (base R warns once per non-finite value).
7.  **[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
    does not use an FFT**, even though an FFT would be faster for long
    filters, because FFT convolution loses accuracy next to large values
    (a `1e12` spike would ruin nearby outputs).
