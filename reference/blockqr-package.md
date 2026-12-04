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
  `"auto"` sends small problems to base R.

- `blockqr.threads`: threads for
  [`bdist()`](https://ian-flores.github.io/blockqr/reference/bdist.md)
  and
  [`bfilter()`](https://ian-flores.github.io/blockqr/reference/bfilter.md)
  (OpenMP builds only; default: number of physical cores).

- QR: `blockqr.nb` (block size, default 32), `blockqr.p_min`,
  `blockqr.work_min`, `blockqr.tall_max`, `blockqr.tall_p_min` (see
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
  var(), dist(), scale(), acf() and filter() code adapted from R's stats
  package; dqrdc2 algorithm) \[copyright holder\]
