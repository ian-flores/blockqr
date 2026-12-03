# How it works

This page is for readers who want the algorithms. Most of it is about
the QR decomposition (`src/bqr.c`); the last sections cover the other
functions.

## Overview

| function | replaces | notes |
|----|----|----|
| `bqr(x, tol, nb, path)` | `qr(x, tol, LAPACK = FALSE)` | `"qr"` object; base `qr.*` work on it |
| `bqr_qty`, `bqr_qy`, `bqr_coef` | `qr.qty`, `qr.qy`, `qr.coef` | blocked; helps with many right-hand sides |
| `bqr_lm_fit(x, y, tol)` | `.lm.fit` (`Cdqrls`) | same return list |
| `bqr_lm.fit`, `bqr_lm.wfit` | `lm.fit`, `lm.wfit` | R’s code with only the `Cdqrls` call swapped |
| `blm(formula, data, ...)` | `lm(...)` | same signature, returns `"lm"` / `"mlm"` |
| `bqr_glm.fit` | `glm.fit` | `glm(..., method = bqr_glm.fit)` |
| `bcor`, `bcov`, `bvar` | `cor`, `cov`, `var` | `src/bcov.c` |
| `bdist` | `dist` | `src/bdist.c` |
| `bscale` | `scale` | `src/bscale.c` |
| `bacf` | `acf` | `R/bacf.R` (FFT) |
| `bfilter` | `filter` | `src/bfilter.c` |

## The QR decomposition

Used by
[`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md),
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md),
[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
and the `bqr_lm*` functions.

### The idea

A Householder QR applies one reflector `H_j = I - v_j v_j^T / v1_j` per
column. LINPACK applies each reflector to all remaining columns right
away, one level-1 BLAS pass at a time. A blocked QR collects `nb`
reflectors into the compact WY form `Q = I - V T V^T` and applies them
to the rest of the matrix in one go, with two `dgemm` calls and one
`dtrmm`.

The difficulty is that `dqrdc2` decides *during* the sweep whether each
column is kept. That decision depends on the column’s remaining norm
after all earlier reflectors. In a blocked code, columns outside the
current panel have not received the panel’s reflectors yet, so their
norms are not up to date. `blockqr` handles this with a left-looking
panel.

### The panel loop

`bqr(x, tol, nb)` processes columns in panels of `nb`:

1.  **Initial norms**, as in `dqrdc2`: `qraux[j] = ||x[, j]||`, and
    `work[j, 1] = work[j, 2] = qraux[j]` (`work[j, 2]` is 1 for zero
    columns).
2.  **Catching up a column.** When a column arrives at position `l`, it
    is given the reflectors of the current panel that it is missing
    (`l0..l-1`), with `dgemv` against the panel’s `V` and `T`. A leading
    sub-block of a forward `T` is the `T` of that sub-product, so a
    column that needs only some of the reflectors gets exactly those.
    The `dqrdc2` norm downdates for those steps are then replayed in
    order: `qraux[j] *= sqrt(1 - (|x[l, j]| / qraux[j])^2)`, or the norm
    is recomputed when that factor drops below `1e-6`. This replay
    matches `dqrdc2` up to rounding, for two reasons. Row `l` of a
    column is final once reflector `l` has been applied. And the norm of
    rows `l+1..n` does not change under the later reflectors, which are
    orthogonal.
3.  **The pivoting test**, the same as in `dqrdc2`. If
    `qraux[l] < work[l, 2] * tol`, the column moves to the end of the
    *whole* matrix, the following columns shift left, and the column
    that now sits at `l` is caught up and tested in turn.
4.  **Making the reflector**, with `dqrdc2`’s formulas:
    `nrmxl = sign(||x[l:n, l]||, x[l, l])`, scale by `1 / nrmxl`,
    `v1 = 1 + x[l, l]`, `qraux[l] = v1`, `x[l, l] = -nrmxl`. LAPACK’s
    `dlarfg` is deliberately not used, because it handles zero
    sub-columns and tiny norms differently.
5.  **Updating the rest of the matrix** at the end of each panel:
    `C <- (I - V T^T V^T) C` for the untouched columns, then their norm
    downdates are replayed. Columns that were rejected *inside* the
    panel have already received some of its reflectors, so they are
    finished one at a time.
6.  **Rank** is `min(k - 1, n)`, as in `dqrdc2`. The output is already
    in LINPACK layout, so no conversion is needed.

[`bqr_qty()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md),
[`bqr_qy()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
and
[`bqr_coef()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
apply `Q^T` and `Q` blockwise with the same compact-WY kernel. Following
`dqrsl`, they use only reflectors `1..min(rank, n - 1)` and skip any
with `qraux[j] == 0`.

### When the blocked path is used

With `path = "auto"` (the default), the blocked code runs only when
`p >= 64` and `n * p^2 >= 2e8`. Otherwise the call goes to base R. Both
thresholds come from the benchmarks and can be changed with
`options(blockqr.p_min = , blockqr.work_min = )`. Use
`path = "blocked"`, `path = "base"`, or `options(blockqr.path = )` to
force one route.

## Correlation and covariance

Base R’s `C_cov` loops over every pair of columns and forms one
long-double dot product per pair, with the means subtracted inside the
loop. [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
centres each column once, using base R’s two-pass mean, and then gets
every cross product from a single `dsyrk` (or `dgemm` for `cor(x, y)`)
call. Variances and the scales of correlations are still summed in long
double, as in base R.

For `use = "pairwise.complete.obs"`, each pair has its own set of rows.
With `z` the zero-filled data and `m` its 0/1 missingness pattern, every
pairwise count, sum and sum of squares is a matrix product:
`t(m) %*% m`, `t(z) %*% m`, `t(z^2) %*% m` and `t(z) %*% z`. Columns are
first shifted by their means (correlations do not change), which keeps
the one-pass variance formula accurate. A pair whose sum of squares is
more than 1,000 times its centred sum of squares is recomputed with base
R’s two-pass loop.

### Kendall’s tau

Base R computes Kendall’s tau by comparing every pair of observations,
`O(n^2)` per pair of columns.
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) uses
Knight’s algorithm instead: sort the observations by the first variable
(ties broken by the second), then count how many pairs are out of order
in the second variable with a merge sort, `O(n log n)`. Together with
the numbers of tied pairs this gives exactly the same integer counts
base R sums, and the final division follows base R’s code path for each
`use =` option, so the results are identical.

### Pairwise Spearman

With `use = "pairwise.complete.obs"`, base R loops over pairs of columns
in R, ranks the rows both columns share, and correlates the ranks.
Sorting both columns again for every pair is most of the cost.
[`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) sorts
each column once; for a pair, it walks that order, skips rows missing in
the other column and gives tied values their average rank, so each pair
takes one pass instead of two sorts.

## Distances

Base R visits the data with a stride of `nrow(x)` for every pair.
[`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
copies the data once so each observation is contiguous, and visits pairs
in tiles that stay in cache, in parallel with OpenMP when available. The
per-pair functions are base R’s, with versions unrolled into four
accumulators for data without `NA` or `Inf`.

Euclidean distances on finite data use the Gram matrix: the columns are
centred, the inner products come from 512 x 512 tiles of `dgemm`, and
`d^2 = |a|^2 + |b|^2 - 2 a.b`. That identity cancels digits when a pair
is close relative to the norms. So every pair with
`|a|^2 + |b|^2 > 64 d^2` is recomputed directly.

With missing values, base R sums only the coordinates present in both
rows and scales the sum up to all columns. With `z` the centred data set
to 0 where missing, `q = z^2` and `m` the 0/1 presence pattern, the sums
for every pair are again matrix products: `z z'` (cross products),
`q m'` and `m q'` (each row’s squared norm over the shared coordinates)
and `m m'` (how many coordinates are shared). The same accuracy test and
direct recomputation apply.

Binary distances only depend on which entries are zero. Each row is
packed into 64-bit words (one word for “nonzero”, one for “present”),
and each pair needs only AND, OR, XOR and a population count per word.
The counts are exact integers, so the result is identical to base R.

## Scaling

[`scale()`](https://rdrr.io/r/base/scale.html) builds the centred matrix
with [`sweep()`](https://rdrr.io/r/base/sweep.html), then computes
column scales with [`apply()`](https://rdrr.io/r/base/apply.html), then
divides with another [`sweep()`](https://rdrr.io/r/base/sweep.html).
[`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
does each column in one pass in C, with the same arithmetic:
`x - center`, then `sum(v^2)` over the non-missing values with
long-double accumulation, as R’s
[`sum()`](https://rdrr.io/r/base/sum.html) does. The product `v * v` is
rounded to double before it is added, matching R (a compiler would
otherwise fuse it into one multiply-add and change the last bit).

## Autocorrelation

Base R forms each lag with a direct sum, `O(n)` per lag.
[`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) pads
each series with zeros to at least `n + lag.max` and gets every lag at
once from `ifft(fft(x_u) * Conj(fft(x_v)))`. With missing values, the
zero-filled series gives the same sums, and the number of usable pairs
at each lag (base R’s divisor) comes from the same transform applied to
the missingness pattern, rounded to whole numbers.

## Filtering

[`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
keeps base R’s direct convolution and its order of summation for each
output. It computes 256 outputs at a time so the inner loop runs over
outputs (which vectorizes), finds windows that contain `NA` or `NaN`
from a running count instead of testing every term, and splits the
series across OpenMP threads. Outside macOS the inner loop instead keeps
eight outputs in registers across the whole filter, which gcc compiles
to faster code on x86 and ARM Linux (1.1-1.9x); Apple clang does better
with the plain loop. Both forms add the terms of each output in the same
order.
