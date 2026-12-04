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
#'   `"auto"` sends small problems to base R.
#' * `blockqr.threads`: threads for [bdist()] and [bfilter()] (OpenMP
#'   builds only; default: number of physical cores).
#' * QR: `blockqr.nb` (block size, default 32), `blockqr.p_min`,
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
