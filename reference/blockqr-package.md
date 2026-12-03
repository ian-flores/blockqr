# blockqr: Blocked Householder QR Compatible with R's LINPACK 'dqrdc2'

A blocked (level-3 BLAS) Householder QR that reproduces the limited
column pivoting, rank and storage format of R's `dqrdc2`, plus
[`blm()`](https://ian-flores.github.io/blockqr/reference/blm.md) (an
[`lm()`](https://rdrr.io/r/stats/lm.html) equivalent) and
[`bqr_glm.fit()`](https://ian-flores.github.io/blockqr/reference/bqr_glm.fit.md)
(a [`glm()`](https://rdrr.io/r/stats/glm.html) method).

## Details

Options: `blockqr.path` (`"auto"`, `"blocked"`, `"base"`), `blockqr.nb`
(block size, default 32), `blockqr.p_min` and `blockqr.work_min` (see
[`bqr_use_blocked()`](https://ian-flores.github.io/blockqr/reference/bqr_use_blocked.md)).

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
