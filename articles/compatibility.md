# Compatibility with base R

`blockqr` aims to change only speed. Every function returns what its
base R counterpart returns, with the same `NA` handling, attributes,
errors and warnings. Small inputs go straight to base R
(`path = "auto"`), so they are identical.

## What you can rely on

- **[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md)
  returns a genuine `"lm"` (or `"mlm"`) object.** It is a copy of
  [`stats::lm()`](https://rdrr.io/r/stats/lm.html) with only the
  internal QR call swapped, so
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html), weights, offsets and
  `na.action` all use R’s own code. Aliased terms get `NA`, and it is
  the same term as in [`lm()`](https://rdrr.io/r/stats/lm.html).
- **[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
  is a copy of [`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html)**
  with only the weighted least-squares step swapped.
- **[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md)
  returns a standard `"qr"` object** that base
  [`qr.coef()`](https://rdrr.io/r/base/qr.html),
  [`qr.qty()`](https://rdrr.io/r/base/qr.html),
  [`qr.Q()`](https://rdrr.io/r/base/qraux.html),
  [`qr.R()`](https://rdrr.io/r/base/qraux.html) and the rest work on.
  `rank` and `pivot` are identical to
  [`qr()`](https://rdrr.io/r/base/qr.html).

For every function:

| function | values | same as base R, exactly |
|----|----|----|
| [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md), [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md), [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md) | agree to rounding (about `1e-15` relative on well-conditioned designs) | rank, pivoting, `NA` coefficients, object layout, errors |
| [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md), [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md) | agree to rounding (typically `1e-16` to `1e-14` relative; `use = "pairwise.complete.obs"` on badly scaled data up to about `1e-11`, see below); Kendall: identical | `NA` pattern for every `use =` option, dimnames, clamping to \[-1, 1\], errors, “standard deviation is zero” warning |
| [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md) | agree to rounding (about `1e-15` relative); binary: identical | `NA` handling and rescaling when coordinates are missing, all attributes except `call` |
| [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md) | identical, bit for bit | `"scaled:center"` / `"scaled:scale"` attributes, dimnames, errors |
| [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) | agree to rounding (about `1e-15` relative to the lag-0 value) | every component of the `"acf"` object except the values |
| [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md) | agree to rounding (identical in the benchmarks) | `NA` positions, `"ts"` attributes, errors |

## Known differences

1.  **Results agree to rounding, not always bit for bit.** Model fits,
    Pearson and Spearman correlations,
    [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md)
    and euclidean
    [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
    add numbers in a different order from base R.
    ([`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md),
    [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md),
    Kendall correlations and the other
    [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
    methods give base R’s exact bits.) This matters for code that tests
    results with [`identical()`](https://rdrr.io/r/base/identical.html),
    and for exact ties: two distances or correlations that are equal in
    base R can differ in the last bit, which can change a rank or the
    order in which [`hclust()`](https://rdrr.io/r/stats/hclust.html)
    merges. Euclidean
    [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
    on fewer than 10 columns gives base R’s exact bits; set
    `options(blockqr.dist_gram_min = Inf)` to get them at every width.
    Pairwise-complete correlations (`use = "pairwise.complete.obs"`) use
    a one-pass formula and recompute with base R’s two-pass loop any
    pair that would lose more than about three digits; pairs within that
    limit can differ more than usual on badly scaled data (a large
    common offset such as `1e8` with missingness that differs between
    pairs), by up to about `1e-11` in our tests.
2.  **A column right at the rank tolerance.** The decision to drop a
    column can differ from base R when the column’s remaining relative
    norm is within about `1e-9` of `tol`. Real data essentially never
    lands there, and base R’s own decision varies in the same window
    between BLAS builds.
3.  **Ill-conditioned designs.** As the condition number grows, both
    base R and `blockqr` lose digits, and not the same ones. On the
    Longley data `blockqr`’s coefficients are about 40 times further
    from the exact answer than base R’s; on random ill-conditioned
    designs about as far. Both stay far inside what the condition number
    allows.
4.  **[`glm()`](https://rdrr.io/r/stats/glm.html) with
    [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md).**
    Pass the name, `method = "bqr_glm.fit"`, with `blockqr` attached. If
    you pass the function itself, `fit$method` stores the whole
    function. [`glm()`](https://rdrr.io/r/stats/glm.html) also fills in
    default `control` settings only for `"glm.fit"`, so `fit$control`
    holds exactly what you passed.
5.  **`call`** records the call to the `blockqr` function.
6.  **One warning base R raises by accident is not reproduced.** For
    Kendall correlations with `use = "everything"` and a column
    containing `NA`, base R sometimes warns “the standard deviation is
    zero” because it reads an uninitialized value. The values are the
    same.
7.  **Handed to base R unchanged:** `type = "partial"` in
    [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md),
    `method = "recursive"` and series with `Inf` in
    [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md),
    and `method = "binary"` on data with `Inf` in
    [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md).

Corner cases inside the `“qr”` object

- The columns of `$qr` after `rank` (the dropped columns) contain
  rounding noise in both base R and `blockqr`, and the noise differs.
  Base R never reads them.
- If an accepted column has a norm estimate above `tol` but an exact
  remaining norm of zero, both codes leave the estimate in `qraux`,
  which base R’s `dqrsl` misreads. `blockqr` reproduces this. No
  realistic input triggers it.
- Several responses (`lm(cbind(y1, y2) ~ x)`) give the same bits as
  fitting each response alone, as in base R.
  [`bqr_qty()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md),
  [`bqr_qy()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
  and
  [`bqr_coef()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
  with a matrix apply the reflectors to all columns at once, so there a
  column’s last bits can depend on the others.

## How it is checked

The test suite runs about 16,500 comparisons against the base R
functions themselves, on inputs chosen to break the fast formulas.
Beyond that:

| check | what it does | result |
|----|----|----|
| Random inputs | thousands of random inputs per function, compared with base R | 153,089 checks, 0 failures |
| R’s own tests | R’s regression tests and help examples, run with `blockqr` in place of base R | 79 of 90 files identical; the rest differ only by rounding |
| Other packages | tests and examples of 13 packages, run with `blockqr` in place of base R | 162 of 171 scripts identical; the rest differ only by rounding |
| Threads | every threaded kernel at 1, 2, 3 and 8 threads | bit-identical |
| BLAS libraries | the test suite with reference BLAS, OpenBLAS and Intel MKL | all pass |
| Memory checkers | AddressSanitizer and UndefinedBehaviorSanitizer (gcc and clang), valgrind, rchk | no reports |
| Accuracy | error against a 256-bit reference on hard inputs | as accurate as base R or more, except some ill-conditioned regressions (above) |
| Coverage | lines of R and C code run by the tests | 94% overall, 97% of the C code |

The full account of each check, what it found and how to run it is in
[`validation/README.md`](https://github.com/ian-flores/blockqr/tree/main/validation#readme).

## On this page
