# Toward an R Core patch

`blockqr` is also meant as evidence that base R could adopt a blocked
`dqrdc2`. This page lists what such a patch would involve.

## The code

- A C (or Fortran 90) version of the algorithm in `src/appl/` that
  replaces `dqrdc2` in `qr.default` and `dqrls` (that is, `Cdqrls` for
  `lm.fit`, `.lm.fit` and `glm.fit`). `lm.influence` does not need a
  change: it reuses the model’s stored `qr` and only calls `dqrsl`.
- The interface `(x, ldx, n, p, tol, rank, qraux, pivot, work)` can
  stay. Only the workspace grows, from `2p` to about
  `2p + n*nb + nb^2 + nb*p` doubles, so either callers allocate it or
  the routine uses `R_alloc`.
- The old `dqrdc2` symbol has to stay, because compiled code in packages
  links to it (for example `MASS` and `nlme`). A reverse-dependency
  check would give the full list. The new routine would get a new name,
  such as `dqrdc3`.
- `dqrsl`-based code (`qr.qty`, `qr.coef`, `qr.resid`, `qr.fitted`,
  `dqrls`) works unchanged. A blocked `dqrsl` for many right-hand sides
  would be a separate, optional patch. For a single `y` it gains
  nothing.

## Decisions for R Core

- **Rounding-level changes.** Rank and pivot decisions stay the same
  (except for columns within about `1e-9` relative of `tol`, where base
  R already varies across BLAS builds), but numbers change in the last
  digits. `.Rout.save` files and tests that print `qr` internals, or
  residuals beyond about 7 digits, would need updating.
- **Small problems.** These should keep the unblocked path, below a size
  threshold or by using `nb = 1`, which reduces to `dqrdc2`’s order.
  That keeps their cost and output identical.
- **BLAS dependence.** A multithreaded `dgemm` is not bitwise
  reproducible across thread counts. The level-1 calls in `dqrdc2` are
  much less sensitive in practice.
- **Block size.** It could be fixed (for example 32) or exposed as an
  option.

## Validation before proposing

- Run R’s own test suite (`make check-all`).
- Run CRAN-wide reverse-dependency checks, focusing on packages that
  compare `lm` output closely.
- Benchmark and test with the reference BLAS, OpenBLAS, MKL and
  Accelerate.
