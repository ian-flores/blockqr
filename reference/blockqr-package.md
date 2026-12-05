# blockqr: Faster Drop-in Replacements for Base R Numerical Routines

Faster versions of base R routines that return the same results:

## Details

- [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md),
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md),
  [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
  and friends: a blocked (level-3 BLAS) Householder QR that reproduces
  the pivoting, rank and storage format of R's `dqrdc2`, for
  [`qr()`](https://rdrr.io/r/base/qr.html),
  [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`glm()`](https://rdrr.io/r/stats/glm.html).

- [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
  [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md),
  [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md) for
  [`cor()`](https://rdrr.io/r/stats/cor.html),
  [`cov()`](https://rdrr.io/r/stats/cor.html) and
  [`var()`](https://rdrr.io/r/stats/cor.html).

- [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  for [`dist()`](https://rdrr.io/r/stats/dist.html).

- [`bscale()`](https://ian-flores.github.io/blockqr/reference/bscale.md)
  for [`scale()`](https://rdrr.io/r/base/scale.html).

- [`bacf()`](https://ian-flores.github.io/blockqr/reference/bacf.md) for
  [`acf()`](https://rdrr.io/r/stats/acf.html).

- [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
  for [`filter()`](https://rdrr.io/r/stats/filter.html).

Options:

- `blockqr.path` (`"auto"`, `"blocked"`, `"base"`): which code to use;
  `"auto"` sends small problems to base R. The default for every
  function's `path` argument, and the only control for
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md),
  [`bqr_lm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md),
  [`bqr_lm.wfit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm.fit.md)
  and
  [`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md),
  which have none.

- `blockqr.verbose` (default `FALSE`): if `TRUE`, every call that
  decides its route with `path = "auto"` reports it with
  [`message()`](https://rdrr.io/r/base/message.html), e.g.
  `bdist: blocked kernel (Gram path)` or `blm: base R (.lm.fit)` (a
  [`glm()`](https://rdrr.io/r/stats/glm.html) fit reports once, not once
  per iteration).

- `blockqr.threads`: default for the `threads` argument of
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md),
  [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md),
  [`bcor()`](https://ian-flores.github.io/blockqr/reference/bcor.md) and
  [`bcov()`](https://ian-flores.github.io/blockqr/reference/bcor.md)
  (OpenMP builds only; default: number of physical cores).
  [`bvar()`](https://ian-flores.github.io/blockqr/reference/bcor.md) and
  Pearson correlations use the BLAS's own threads instead.

- QR: `blockqr.nb` (block size, default 32: the default `nb` of
  [`bqr()`](https://ian-flores.github.io/blockqr/reference/bqr.md),
  [`bqr_lm_fit()`](https://ian-flores.github.io/blockqr/reference/bqr_lm_fit.md),
  [`bqr_qty()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md),
  [`bqr_qy()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md)
  and
  [`bqr_coef()`](https://ian-flores.github.io/blockqr/reference/bqr_qty.md),
  and the block size of
  [`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) and
  the other model fits), `blockqr.p_min`, `blockqr.work_min`,
  `blockqr.tall_max`, `blockqr.tall_p_min`, `blockqr.fast_blas` (see
  [`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)).

- Cutoffs for `"auto"`: `blockqr.cov_work_min`, `blockqr.dist_work_min`,
  `blockqr.dist_gram_min`, `blockqr.scale_min`,
  `blockqr.acf_fft_min_lag`, `blockqr.filter_min_len`,
  `blockqr.filter_work_min` (see each function's help page).

## See also

Useful links:

- <https://ian-flores.github.io/blockqr/>

- <https://github.com/ian-flores/blockqr>

- Report bugs at <https://github.com/ian-flores/blockqr/issues>

## Author

**Maintainer**: Ian Flores <iflores.siaca@hey.com>

Other contributors:

- R Core Team (lm.fit(), lm.wfit(), glm.fit(), lm(), cor(), cov(),
  var(), dist(), acf() and filter() code adapted from R's stats package,
  scale() code from R's base package; dqrdc2 algorithm) \[copyright
  holder\]
