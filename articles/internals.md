# How it works

This page is for readers who want the algorithm. The source is
`src/bqr.c`.

## The idea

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

## The panel loop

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

## Functions and what they replace

| function | replaces | notes |
|----|----|----|
| `bqr(x, tol, nb, path)` | `qr(x, tol, LAPACK = FALSE)` | `"qr"` object; base `qr.*` work on it |
| `bqr_qty`, `bqr_qy`, `bqr_coef` | `qr.qty`, `qr.qy`, `qr.coef` | blocked; helps with many right-hand sides |
| `bqr_lm_fit(x, y, tol)` | `.lm.fit` (`Cdqrls`) | same return list |
| `bqr_lm.fit`, `bqr_lm.wfit` | `lm.fit`, `lm.wfit` | R’s code with only the `Cdqrls` call swapped |
| `blm(formula, data, ...)` | `lm(...)` | same signature, returns `"lm"` / `"mlm"` |
| `bqr_glm.fit` | `glm.fit` | `glm(..., method = bqr_glm.fit)` |

## When the blocked path is used

With `path = "auto"` (the default), the blocked code runs only when
`p >= 32` and `n * p^2 >= 2e8`. Otherwise the call goes to base R. Both
thresholds come from the benchmarks and can be changed with
`options(blockqr.p_min = , blockqr.work_min = )`. Use
`path = "blocked"`, `path = "base"`, or `options(blockqr.path = )` to
force one route.
