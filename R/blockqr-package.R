#' blockqr: Faster Drop-in Replacements for Base R Numerical Routines
#'
#' Faster versions of base R routines that return the same results:
#'
#' * [bqr()], [blm()], [bqr_glm.fit()] and friends: a blocked (level-3
#'   BLAS) Householder QR that reproduces the pivoting, rank and storage
#'   format of R's `dqrdc2`, for `qr()`, `lm()` and `glm()`.
#' * [bcor()], [bcov()], [bvar()] for `cor()`, `cov()` and `var()`.
#' * [bdist()] for `dist()`.
#' * [bscale()] for `scale()`.
#' * [bacf()] for `acf()`.
#' * [bfilter()] for `filter()`.
#'
#' Options:
#' * `blockqr.path` (`"auto"`, `"blocked"`, `"base"`): which code to use;
#'   `"auto"` sends small problems to base R. The default for every
#'   function's `path` argument, and the only control for [blm()],
#'   [bqr_lm.fit()], [bqr_lm.wfit()] and [bqr_glm.fit()], which have none.
#' * `blockqr.verbose` (default `FALSE`): if `TRUE`, every call that
#'   decides its route with `path = "auto"` reports it with [message()],
#'   e.g. `bdist: blocked kernel (Gram path)` or
#'   `blm: base R (.lm.fit)` (a `glm()` fit reports once, not once per
#'   iteration).
#' * `blockqr.threads`: default for the `threads` argument of [bdist()],
#'   [bfilter()], [bcor()] and [bcov()] (OpenMP builds only; default:
#'   number of physical cores). [bvar()] and Pearson correlations use the
#'   BLAS's own threads instead.
#' * QR: `blockqr.nb` (block size, default 32: the default `nb` of
#'   [bqr()], [bqr_lm_fit()], [bqr_qty()], [bqr_qy()] and [bqr_coef()],
#'   and the block size of [blm()] and the other model fits), `blockqr.p_min`,
#'   `blockqr.work_min`, `blockqr.tall_max`, `blockqr.tall_p_min`,
#'   `blockqr.fast_blas` (see
#'   [bqr_use_blocked()]).
#' * Cutoffs for `"auto"`: `blockqr.cov_work_min`, `blockqr.dist_work_min`,
#'   `blockqr.dist_gram_min`, `blockqr.scale_min`,
#'   `blockqr.acf_fft_min_lag`, `blockqr.filter_min_len`,
#'   `blockqr.filter_work_min` (see each function's help page).
#'
#' @keywords internal
#' @useDynLib blockqr, .registration = TRUE
#' @import stats
#' @importFrom utils globalVariables
"_PACKAGE"
