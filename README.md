# blockqr

`blockqr` is a blocked, level-3 BLAS Householder QR that is a drop-in
replacement for R's LINPACK-derived `dqrdc2`. That is the routine behind
`qr(x, LAPACK = FALSE)`, `lm()`, `lm.fit()`, `.lm.fit()` and `glm.fit()`,
through `Cdqrls`. `blockqr` keeps R's semantics exactly: the same
limited-pivoting rank decisions, the same `pivot`, the same `NA` aliasing,
and the same `qr`/`qraux` storage format. The package is meant both for
CRAN and as evidence for a possible R Core patch.

```r
library(blockqr)
q   <- bqr(X)                                       # like qr(X); qr.coef(q, y) etc. work
fit <- blm(y ~ ., data = d)                         # a genuine "lm" object
gfit <- glm(y ~ ., binomial, d, method = bqr_glm.fit)  # glm() method hook
```

Small problems are forwarded automatically to the base R code, where
blocking does not pay off. This is controlled by `path = "auto"` and
`bqr_use_blocked()`. `path = "blocked"` or `path = "base"`, or
`options(blockqr.path = )`, forces one route.

## Motivation

`dqrdc2` (Ross Ihaka, 1995) is a modified LINPACK `dqrdc`. Each Householder
step updates every trailing column with a `ddot` and an `daxpy`, which are
level-1 BLAS. That is memory-bound: an optimized multithreaded BLAS such as
OpenBLAS, MKL or Accelerate can hardly speed it up, because every column
pass streams the whole trailing matrix through memory once per reflector.
LAPACK's `dgeqrf` and `dgeqp3` group `nb` reflectors into a compact WY
representation `Q = I - V T V^T` and update the trailing matrix with
`dgemm`. That is level 3, cache-friendly, and parallelises well.

R cannot just switch `lm()` to LAPACK, because the pivoting semantics
differ:

* `dgeqp3` does **full column pivoting**. It reorders every column by
  remaining norm, so `pivot` is a permutation of all columns even for
  full-rank designs. Coefficients and `effects` then come out in a
  different order, and `qr()$rank` is not defined (LAPACK `qr()` reports
  `rank = min(n, p)`).
* `dqrdc2` does **limited pivoting**. Columns are kept in their original
  order, and a column is moved to the end only when its norm, after
  removing the previously accepted columns, drops below
  `tol * (original norm)`. This is what gives `lm()` its behaviour: aliased
  terms get `NA` coefficients, the *later* of two collinear terms is the
  one that is dropped, and `effects[1:rank]` correspond to the leading
  terms in formula order (which `anova.lm` depends on).
* The storage differs too. LINPACK keeps `qraux[j]` = the first element `v1`
  of the Householder vector `v`, with `H = I - v v^T / v1`, and the
  diagonal of R in `x[j,j]`. LAPACK uses `tau` with an implicit unit
  leading element. `qr.coef`, `qr.qty`, `qr.qy`, `qr.resid` and
  `qr.fitted` call the LINPACK `dqrsl`, which assumes the LINPACK layout.

So a drop-in replacement has to be blocked *and* reproduce the `dqrdc2`
norm-downdating rank test.

## Algorithm (src/bqr.c)

`bqr(x, tol, nb)` processes the columns in panels of `nb`:

1. **Initial norms** are computed as in `dqrdc2`: `qraux[j] = ||x[,j]||`,
   `work[j,1] = work[j,2] = qraux[j]` (with `work[j,2]` set to 1 for zero
   columns).
2. **Left-looking within the panel.** When a column arrives at position
   `l`, any reflectors from the current panel that it has not yet received
   are applied to it. These are reflectors `l0..l-1`, applied with
   `dgemv` against the panel's explicit `V` and `T`. The principal
   sub-block of a forward `T` is the `T` of the sub-product, so a column
   that only needs a subset gets exactly that subset. The `dqrdc2` norm
   downdates for those steps are then *replayed* in order:
   `qraux[j] *= sqrt(1 - (|x[l,j]|/qraux[j])^2)`, or the norm is recomputed
   when that factor is below `1e-6`. Two facts make the replay exact up to
   rounding: row `l` of a column is final once reflector `l` has been
   applied, and the norm of rows `l+1..n` does not change under the later,
   orthogonal reflectors.
3. **Limited-pivoting test** (identical to `dqrdc2`): if
   `l < k` and `qraux[l] < work[l,2] * tol`, the column is moved to the end of
   the *whole* matrix, the following columns shift left, `k` is
   decremented, and the column that now sits at `l` is brought up to date
   and tested in turn.
4. **Reflector generation** uses the `dqrdc2` formulas exactly:
   `nrmxl = sign(||x[l:n,l]||, x[l,l])`, scale by `1/nrmxl`, `v1 = 1 + x[l,l]`,
   `qraux[l] = v1`, `x[l,l] = -nrmxl`. No reflector is made when `l = n` or
   when the remaining column is exactly zero. In that case `qraux[l]` keeps
   the downdated norm, as in `dqrdc2`. `dlarfg` is deliberately *not* used:
   it treats an already-zero subcolumn differently (`tau = 0` and no sign
   flip) and rescales tiny norms differently.
5. **Trailing update** at the end of each panel: the columns `lend..p` that
   have not been touched are updated with `C <- (I - V T^T V^T) C`, using
   two `dgemm` calls and one `dtrmm`. Their norm downdates are then
   replayed as in step 2. Columns that were rejected *inside* this panel
   have already received some of the panel's reflectors. Those columns sit
   in a contiguous tail and are finished individually.
6. Rank is `min(k - 1, n)`, as in `dqrdc2`. The output is already in LINPACK
   format, so no conversion is needed.

`bqr_qty`, `bqr_qy` and `bqr_coef` apply `Q^T` and `Q` blockwise with the
same compact-WY kernel. They follow `dqrsl`'s rules: only reflectors
`1..min(rank, n-1)` are used, and those with `qraux[j] == 0` are skipped.
`bqr_lm_fit` is a `Cdqrls`/`dqrls` equivalent: it does the finite check,
then computes effects, coefficients (zero beyond the rank, in pivoted
order), and residuals.

## Interfaces

| function | replaces | notes |
|---|---|---|
| `bqr(x, tol, nb, path)` | `qr(x, tol, LAPACK = FALSE)` | `"qr"` object, base `qr.*` work on it |
| `bqr_qty`, `bqr_qy`, `bqr_coef` | `qr.qty`, `qr.qy`, `qr.coef` | blocked; helps for many RHS |
| `bqr_lm_fit(x, y, tol)` | `.lm.fit` (`Cdqrls`) | same list |
| `bqr_lm.fit`, `bqr_lm.wfit` | `lm.fit`, `lm.wfit` | R's code with only the `Cdqrls` call swapped |
| `blm(formula, data, ...)` | `lm(...)` | same signature; returns class `"lm"`/`"mlm"`. `lm()` has no fitter hook, hence a separate function |
| `bqr_glm.fit` | `glm.fit` | use `glm(..., method = bqr_glm.fit)`; R's IRLS code with only the WLS step swapped |

`blm()`, `bqr_lm.fit()`, `bqr_lm.wfit()` and `bqr_glm.fit()` are copies
of the corresponding `stats` functions (R 4.5.2). The only change is
that the internal `.Call(C_Cdqrls, ...)` becomes `bqr_lm_fit()`. All
downstream behaviour (`summary`, `anova`, `predict`, `confint`, `vcov`,
influence measures, weights, offsets, `na.action`, `singular.ok`) is
therefore R's own. The package is GPL (>= 2) because this code, and the
`dqrdc2` algorithm it reproduces, come from R's GPL sources.

## Existing packages

These packages, as far as we know at the time of writing, fit linear
models or GLMs faster than base R, but none reproduces `dqrdc2`'s
limited pivoting. Their rank-deficient fits and aliasing pattern can
therefore differ from `lm()`/`glm()`:

* **RcppEigen `fastLm()`**: Eigen decompositions, by default
  column-pivoted Householder QR (full pivoting by norm), plus unpivoted
  QR, Cholesky (LLT/LDLT), SVD and eigen methods. Its documentation notes
  that the rank-deficient handling differs from `lm()`.
* **RcppArmadillo `fastLm()`**: Armadillo `solve()`. It does not detect
  rank deficiency the way `lm()` does.
* **fastglm**: IRLS with the Eigen decompositions listed above
  (column-pivoted QR by default).
* **speedglm**: works on cross-products `X'WX` with a Cholesky or QR of
  the small matrix. This is fast, but it squares the condition number and
  uses its own rank test.
* **fastQR**: Armadillo/LAPACK-based QR utilities, with LAPACK
  conventions and no LINPACK limited pivoting.

`blockqr` targets the case where *exact* `lm`/`glm` semantics matter:
the same `NA` coefficients, the same `effects` order for sequential
`anova`, and a valid `"lm"` object. It gives up the extra speed that
Cholesky on `X'X` would bring.

## Compatibility guarantees (what the tests check)

The test suite runs 4,977 expectations (0 failures) across `bqr()`, `bqr_qty()`/`bqr_coef()`, the small-problem fallback, `bqr_lm.fit()`, `blm()` and `bqr_glm.fit()`. Each case is compared against `base::qr(x, tol)` and
`.lm.fit`/`lm.fit`:

* `rank` and `pivot` are **identical** (`expect_identical`). This holds for
  random full-rank matrices (tall and square; `p` below, equal to, above,
  and not a multiple of `nb`; `nb` from 1 to 200). It also holds for wide
  matrices (`n < p`), for `p = 1`, `n = 1`, all-zero and empty matrices,
  for exact collinearity at the start, in the middle, at panel boundaries,
  and at the end, for many duplicated columns, for zero columns, for
  near-collinearity at `1e-3 .. 1e-10`, for `tol` in
  `{1e-7, 1e-4, 1e-3, 0.5}`, for columns scaled by `1e-8`/`1e8` (including
  collinearity across a `1e16` scale gap), and for `model.matrix` dummy
  traps. Finally, a randomized fuzz of 150 designs (300 decompositions)
  mixes column scales, random exact linear combinations, and columns
  within a factor of 2 of the tolerance boundary.
* `qr[, 1:rank]`, `qraux[1:rank]`, and the base `qr.coef`, `qr.qty`,
  `qr.qy`, `qr.fitted`, `qr.resid`, `qr.Q` and `qr.R` (first `rank` rows),
  all applied to the `bqr` object, agree with base to `all.equal`
  tolerance `1e-10`. For ill-conditioned full-rank designs the tolerance
  is `max(1e-10, 100 * eps / delta)`, capped at `1e-6`: base and `bqr`
  then only agree to `cond(X) * eps`, which is a property of the problem,
  not of either algorithm.
* The `NA` pattern of `qr.coef`, and of `lm.fit`-style coefficients, is
  identical. On `mtcars`, `model.matrix(mpg ~ cyl + hp + wt + hp2 + cyl2 + qsec)`
  has `hp2 = 2*hp - wt` and an aliased copy of a factor.
  `bqr_lm_fit` reproduces `coef(lm(...))` there, including its `NA`s.
* Non-finite input is an error, as in base (`qr()` errors from
  `.Fortran(NAOK = FALSE)`, `Cdqrls` from its own check).
* Column names are permuted exactly as in `qr.default`. Row names and other
  `dimnames` are kept.

### Known and documented deviations

1. **The R22 block (columns `rank+1..p` of `$qr`, rows `rank+1..n`) and
   `qraux[rank+1..p]` are not bitwise or `1e-10`-comparable.** By
   construction these columns had a remaining norm below `tol * original`,
   so their entries are cancellation noise of size about `eps * ||x_j||`
   (or `tol * ||x_j||`). The Householder vectors that `dqrdc2` then builds
   from that noise are essentially arbitrary, and they also differ between
   two BLAS builds running base R's own code. The tests require only that
   this block is below `2 * max(tol, 1e-6) * max ||x_j||`. Base R
   consumers never read it: `qr.qty`, `qr.coef` and the rest use only the
   first `rank` reflectors, and `qr.R` returns it as noise in both cases.
2. **Floating-point association differs**. `ddot`/`daxpy` against
   `dgemm`/`dgemv` sums in a different order, and a recomputed norm in a
   downdate is taken after the later panel reflectors rather than
   immediately. Results therefore agree to rounding, not bitwise. For the
   rank decision this matters only when a column's downdated relative norm
   lies within a few ulps of `tol`. No such case appeared in the fuzz
   (including columns placed within a factor of 2 of `tol`), but one could
   be constructed. In that case either decision is numerically equally
   justified.
3. **Pathological `nrmxl == 0` columns.** If an accepted column has a
   downdated norm estimate `>= tol * original` but an exact remaining norm
   of zero, both codes skip the reflector and leave the estimate in
   `qraux`, which `dqrsl` then misuses. `bqr` reproduces that behaviour; it
   does not fix it. No realistic input triggers it.
4. **`bqr_lm_fit` with an exactly zero diagonal in R11** (impossible unless
   case 3 applies): `dqrsl` stops back-substitution partway with `info`,
   while `bqr_lm_fit` skips the solve entirely. This is not reachable in
   practice.
5. `bqr_coef` uses `backsolve` and so returns a full `p x ny` matrix with
   dimnames like `qr.coef`. For `p > n` it relies on `rank <= n`, as base
   does.

## Results

See `inst/bench/RESULTS.md` for the full tables and `inst/bench/results.csv`
for the raw data.

Apple Silicon, R 4.5.2, OpenBLAS 0.3.31; speedup = time(base) / time(blockqr):

| n x p | 1 thread | default threads |
|---|---:|---:|
| 1e4 x 200 | 2.2x | 1.7x |
| 1e4 x 1000 | 4.1x | 3.3x |
| 1e5 x 200 | 2.1x | 8.1x |
| 1e5 x 1000 | 3.2x | 17.3x |
| `lm()` vs `blm()`, 1e5 x 200 | 1.8x | 5.0x |
| `glm()` binomial vs `method = bqr_glm.fit`, 1e5 x 200 | 1.7x | 4.7x |

QR kernel at nb = 32. With threads, part of the gain is that base `dqrdc2`
gets about 2x *slower* under multithreaded OpenBLAS at n = 1e5 (level-1 BLAS
threading overhead). Small problems (p <= 50 with n <= 1e4) are slower when
blocked, so the default `path = "auto"` forwards them to base R.

## What an R Core patch would require

* A C (or Fortran 90) implementation of the algorithm above in
  `src/appl/`, replacing `dqrdc2` in `qr.default`, `dqrls`
  (`Cdqrls` for `lm.fit`, `.lm.fit`, `glm.fit`) and `lm.influence`. The
  interface `(x, ldx, n, p, tol, rank, qraux, pivot, work)` can stay. Only
  the workspace grows, from `2p` to about `2p + n*nb + nb^2 + nb*p`
  doubles, so callers must allocate it or the routine must use
  `R_alloc`. R must keep the old `dqrdc2` symbol, because packages call it
  via `.Fortran(.F_dqrdc2)` or `F77_CALL(dqrdc2)` (for example `MASS`,
  `nlme`, `mgcv`, `survival`, `quantreg`; the usual reverse-dependency
  check would confirm the list). A new name, such as `dqrdc3`, would be
  used internally.
* `dqrsl`-based consumers (`qr.qty`, `qr.coef`, `qr.resid`, `qr.fitted`,
  `dqrls`) work unchanged. A blocked `dqrsl` replacement for many
  right-hand sides is a separate, optional patch. For a single `y` it
  gains nothing.
* Policy decisions R Core would need to make:
  - Results change at the rounding level. Bitwise-reproducibility tests
    and saved `.Rout.save` files that print `qr` internals, R22 noise or
    residuals beyond about 7 digits would change. The rank and pivot
    decisions would not.
  - Very small problems should keep the unblocked path, either below a
    size threshold (`p < nb`) or by setting `nb = 1`, which reduces to
    `dqrdc2` order. This keeps cost and output identical where blocking
    does not help.
  - Results now depend on the BLAS. `dgemm` in a multithreaded BLAS is
    not bitwise reproducible across thread counts. `dqrdc2`'s level-1
    calls are much less sensitive in practice.
  - The block size should either be fixed (for example 32) or be exposed
    as an option.
* Further validation: run the R test suite (`make check-all`) and
  CRAN-wide reverse-dependency checks for packages that compare `lm`
  output closely, and test with the reference BLAS, OpenBLAS, MKL, and
  Accelerate.
