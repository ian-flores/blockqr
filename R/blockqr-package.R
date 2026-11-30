#' blockqr: Blocked Householder QR Compatible with R's LINPACK 'dqrdc2'
#'
#' A blocked (level-3 BLAS) Householder QR that reproduces the limited
#' column pivoting, rank and storage format of R's `dqrdc2`, plus
#' [blm()] (an `lm()` equivalent) and [bqr_glm.fit()] (a `glm()` method).
#'
#' Options: `blockqr.path` (`"auto"`, `"blocked"`, `"base"`),
#' `blockqr.nb` (block size, default 32), `blockqr.p_min` and
#' `blockqr.work_min` (see [bqr_use_blocked()]).
#'
#' @keywords internal
#' @useDynLib blockqr, .registration = TRUE
#' @import stats
#' @importFrom utils globalVariables
"_PACKAGE"
